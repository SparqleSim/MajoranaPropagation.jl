using MajoranaPropagation
using LinearAlgebra
using Test

if !isdefined(Main, :dense_majoranas)
    include("testutils_dense.jl")
end

@testset "Moving Gaussian reference" begin
    # Mode 2 is occupied with probability 0.7. The other modes start with a
    # hopping coherence, so this also tests Wick contractions across the gate.
    nf = 3
    gam = dense_majoranas(nf)
    mask(indices) = MajoranaString(nf, indices).gammas
    generator(indices) = dense_string(mask(indices), nf, gam)
    rotation(indices, angle) = exp(-im * angle / 2 * generator(indices))
    covariance(rho) = [a == b ? 0.0 : real(im * tr(rho * gam[a] * gam[b]))
                       for a in 1:2nf, b in 1:2nf]
    prep = rotation([2, 6], 0.36)
    rho = prep * kron(Diagonal([0., 1.]), Diagonal([0.3, 0.7]), Diagonal([1., 0.])) * prep'
    covariance0 = covariance(rho)
    indices = [[1, 5], [1, 2, 3, 4], [2, 6]]
    angles = [0.57, 0.8, -0.4]
    circuit = [MajoranaRotation(mask(idx)) for idx in indices]
    first_gate, interaction, last_gate = rotation.(indices, angles)
    unitary = last_gate * interaction * first_gate
    ref = gaussian_reference(circuit, angles, covariance0)

    # In this repo M1234 = -(iγ1γ2)(iγ3γ4). The spectator has <iγ3γ4>=0.4,
    # so the forward mean field on modes 1 and 3 replaces θ by -0.4θ.
    # The complementary field on mode 2 commutes with its density matrix.
    mf_unitary = last_gate * rotation([1, 2], -0.4 * angles[2]) * first_gate
    mf_covariance = covariance(mf_unitary * rho * mf_unitary')
    exact_covariance = covariance(unitary * rho * unitary')
    @test ref.covariance ≈ mf_covariance atol=2e-13
    @test maximum(abs, mf_covariance - exact_covariance) > 1e-2
    @test covariance0 == covariance(rho)

    for idx in ([1, 2], [2, 5], [1, 2, 3, 6], collect(1:6))
        observable = MajoranaSum(nf, idx, false)
        result = propagate(ref, observable)
        @test get(storage(result), 0, 0.0) ≈ tr(rho * unitary' * generator(idx) * unitary) atol=3e-13
        if length(idx) == 2
            scalar = propagate(ref, observable; max_weight=0)
            @test all(iszero, terms(scalar))
            @test get(storage(scalar), 0, 0.0) ≈ mf_covariance[idx...] atol=2e-13
        end
    end

    annihilator = MajoranaSum(nf, :f, 1)
    odd = propagate(ref, annihilator)
    odd_dense = unitary' * dense_sum(annihilator, gam) * unitary
    linear = [get(storage(odd), mask([j]), 0.0) for j in 1:2nf]
    for b in 1:2nf
        @test linear[b] ≈ tr(rho * (odd_dense * gam[b] + gam[b] * odd_dense)) / 2 atol=2e-13
        readout = linear[b] - im * sum(linear .* covariance0[:, b])
        @test readout ≈ tr(rho * odd_dense * gam[b]) atol=2e-13
    end
    @test ref.covariance ≈ mf_covariance atol=2e-13  # reusable across observables

    @testset "Degree truncation between gates" begin
        # The inverse gate can recover the discarded quartic only if it survived the first gate.
        gates = fill(MajoranaRotation(mask([1, 2, 3, 4])), 2)
        theta = [0.7, -0.7]
        reference = gaussian_reference(gates, theta, zeros(6, 6))
        observable = VectorMajoranaSum(MajoranaSum(nf, [1, 5], false))
        result = propagate(reference, observable; max_weight=2)
        @test storage(result)[mask([1, 5])] ≈ cos(0.7)^2
        @test all(t -> get_weight(t) <= 2, terms(result))
    end

    @testset "State-weighted budget" begin
        # A large fluctuation on a completely occupied mode has zero norm.
        gamma = zeros(4, 4)
        gamma[1, 2], gamma[2, 1] = 1, -1
        reference = gaussian_reference(MajoranaRotation[], Float64[], gamma)
        observable = 10 * MajoranaSum(2, [1, 2], false) - 10 * MajoranaSum(2, Int[], false) +
                     MajoranaSum(2, [3, 4], false)
        result = propagate(reference, observable; max_terms=1)
        @test length(result) == 1
        @test storage(result)[MajoranaString(2, [3, 4]).gammas] ≈ 1
    end

    @testset "Existing Hubbard gates and Fock state" begin
        gates = [FermionicRotation(:hopup, (1, 2)), FermionicRotation(:nupndn, 1),
                 FermionicRotation(:hopdn, (1, 2))]
        theta = [0.41, -0.72, 0.28]
        fock = FockState(2, [2], [1])
        observable = MajoranaSum(2, :nupndn, 1)
        reference = gaussian_reference(gates, theta, fock)
        exact = overlapwithfock(propagate(gates, observable, theta), fock)
        @test get(storage(propagate(reference, observable)), 0, 0.0) ≈ exact atol=2e-13
    end
end

@testset "Threaded single-observable propagation" begin
    # More strings than the zone backend's threading threshold. Include odd
    # strings, complex coefficients and contractions between different zones.
    nf = 6
    observable = MajoranaSum(ComplexF64, nf, false)
    TT = keytype(storage(observable))
    for mask in 0:(2^(2nf) - 1)
        add!(observable, TT(mask), complex(sin(mask + 1), cos(3mask + 1)))
    end
    gamma = [0.025 * sin(i - j) for i in 1:2nf, j in 1:2nf]
    gates = [MajoranaRotation(MajoranaString(nf, ids)) for ids in
             ([1, 7], [2, 4, 8, 11], [3, 12], [1, 5, 7, 10])]
    angles = [0.2, 0.47, -0.8, -0.31]
    vector = VectorMajoranaSum(observable)
    # The same mask can occur more than once in a vector input.
    push!(vector, TT(73), 2.0im)
    push!(vector, TT(73), -2.0im)
    original_terms, original_coeffs = copy.(storage(vector))
    serial = gaussian_reference(gates, angles, gamma; thread=false)
    parallel = gaussian_reference(gates, angles, gamma; thread=true)
    @test parallel.covariance ≈ serial.covariance atol=1e-14
    for cap in (0, 191, typemax(Int))
        expected = propagate(serial, observable; max_weight=7, min_abs_coeff=0.02, max_terms=cap, thread=false)
        actual = propagate(parallel, observable; max_weight=7, min_abs_coeff=0.02, max_terms=cap, thread=true)
        @test actual isa MajoranaSum
        @test keys(storage(actual)) == keys(storage(expected))
        @test all(k -> isapprox(storage(actual)[k], storage(expected)[k]; atol=1e-12), keys(storage(expected)))
        @test length(actual) <= cap
        for thread in (false, true)
            result = propagate(parallel, vector; max_weight=7, min_abs_coeff=0.02, max_terms=cap,
                               thread, output_type=VectorMajoranaSum)
            @test result isa VectorMajoranaSum
            @test allunique(terms(result))
            converted = storage(MajoranaSum(result))
            @test keys(converted) == keys(storage(expected))
            @test all(k -> isapprox(converted[k], storage(expected)[k]; atol=1e-12), keys(storage(expected)))
        end
    end

    @test storage(vector) == (original_terms, original_coeffs)

    # All scores tie. The global budget keeps the lowest masks across every zone.
    tied = MajoranaSum(Float64, nf, false)
    for mask in 0:2047
        add!(tied, TT(mask), 1.0)
    end
    ref = gaussian_reference(MajoranaRotation[], Float64[], zeros(2nf, 2nf))
    kept = propagate(ref, tied; max_terms=1100, thread=true)
    @test Set(terms(kept)) == Set(TT.(0:1099))
    vector_kept = propagate(ref, tied; max_terms=1100, output_type=VectorMajoranaSum)
    @test Set(terms(vector_kept)) == Set(terms(kept))
end
