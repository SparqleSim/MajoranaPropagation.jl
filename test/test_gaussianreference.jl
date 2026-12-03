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
