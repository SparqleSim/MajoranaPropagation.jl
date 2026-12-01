# A lookup gate must do to a Majorana sum what the Majorana rotations that it recorded do, truncated once after the
# last of them: on every backend, with the strings it makes sorted in by XOR passes or by comparison, and in layers.
# Several branches of a gate may meet in one string, which the backends add up in different orders, so results are
# compared up to rounding. Run the suite with JULIA_NUM_THREADS>1 to exercise the threaded kernels.
using MajoranaPropagation
using PauliPropagation
using LinearAlgebra
using PauliPropagation.PropagationBase: activesum, activesize, activeterms, sortedprefix, mainsum
using Test
using Random

# the helpers on Hubbard circuits and backends
if !isdefined(Main, :hubbard_layer)
    include("test_backends.jl")
end

const lookup_rng = MersenneTwister(11)

# the same strings with the same coefficients up to rounding
function agreeclosely(msum1, msum2; atol=1e-12)
    dict1, dict2 = termdict(msum1), termdict(msum2)
    return keys(dict1) == keys(dict2) && all(abs(coeff - dict2[ms]) < atol for (ms, coeff) in dict1)
end

# the largest difference of two coefficients of the same string, for sums that differ in strings with zero coefficients
function maxdifference(msum1, msum2)
    dict1, dict2 = termdict(msum1), termdict(msum2)
    return maximum(abs(get(dict1, ms, 0.0) - get(dict2, ms, 0.0)) for ms in union(keys(dict1), keys(dict2)))
end

lookupcircuit(circ, thetas) = [LookupGate(gate, theta) for (gate, theta) in zip(circ, thetas)]

# random strings of any weight, odd ones included
function random_msum(n_sites, is_spinful, n_terms)
    msum = MajoranaSum(Float64, n_sites, is_spinful)
    nf = nfermions(msum)
    for _ in 1:n_terms
        MajoranaPropagation.add!(msum, reduce(|, (getinttype(nf)(1) << k for k in 0:2nf-1 if rand(lookup_rng, Bool)); init=getinttype(nf)(0)), randn(lookup_rng))
    end
    return msum
end

# a vector cache of the sum with all strings sorted
function sortedcache(msum)
    prop_cache = PropagationCache(deepcopy(msum))
    merge!(prop_cache)
    return prop_cache
end

lookuprule(gate, msum) = MajoranaPropagation._LookupRule(gate, MajoranaPropagation.termtype(msum), nothing)

const spinless_gates = [(:n, [3]), (:hop, [1, 2]), (:hop, [1, 4]), (:nn, [2, 3]), (:nn, [1, 4]), (:pair, [2, 4])]
const spinful_gates = [(:nup, [2]), (:ndn, [1]), (:nupndn, [2]), (:hole, [3]), (:hopup, [1, 3]), (:hopup, [2, 3]), (:hopdn, [1, 2]),
    (:hop_on_site, [2]), (:hopupdn, [3, 1]), (:pairup, [1, 2]), (:pairdn, [1, 3]), (:Sz, [1])]

@testset "Lookup gates" begin

    @testset "every fermionic rotation" begin
        for (n_sites, is_spinful, gates) in ((4, false, spinless_gates), (3, true, spinful_gates)), (symbol, sites) in gates
            gate = FermionicRotation(symbol, sites)
            msum = random_msum(n_sites, is_spinful, 60)
            for b in backends(msum), theta in (0.37, -1.3, pi / 2, 0.0)
                by_rotations = propagate([gate], b, [theta]; min_abs_coeff=0.0)
                by_lookup = propagate([LookupGate(gate, theta)], b; min_abs_coeff=0.0)
                @test typeof(by_lookup) == typeof(b)
                @test maxdifference(by_rotations, by_lookup) < 1e-13
            end
        end
    end

    @testset "against dense matrices" begin
        nf = 4
        gammas = dense_majoranas(nf)
        msum = random_msum(nf, false, 20)
        for (symbol, sites) in spinless_gates
            generator = dense_sum(MajoranaSum(nf, symbol, sites), gammas)
            U = exp(-0.37im * Matrix(generator))
            evolved = propagate([LookupGate(FermionicRotation(symbol, sites), 0.37)], msum; min_abs_coeff=0.0)
            @test isapprox(dense_sum(evolved, gammas), U' * dense_sum(msum, gammas) * U, atol=1e-11)
        end
        # in circuit order, the first gate acts on the state first
        hop, nn = (dense_sum(MajoranaSum(nf, symbol, [1, 2]), gammas) for symbol in (:hop, :nn))
        onsite = dense_sum(MajoranaSum(nf, :n, 2), gammas)
        U = exp(-1.1im * onsite) * exp(0.4im * nn) * exp(-0.3im * hop)
        fused = LookupGate([FermionicRotation(:hop, [1, 2]), FermionicRotation(:nn, [1, 2]), FermionicRotation(:n, 2)], [0.3, -0.4, 1.1])
        @test isapprox(dense_sum(propagate([fused], msum; min_abs_coeff=0.0), gammas), U' * dense_sum(msum, gammas) * U, atol=1e-11)
    end

    @testset "sequences of Majorana rotations" begin
        nf = 8
        circ, thetas = random_rotation_circuit(nf, 40)
        msum = random_msum(nf, false, 40)
        for b in backends(msum)
            # rotations that do not commute, and the same rotation twice
            for range in (1:1, 2:3, 4:8, 9:16)
                gates, angles = [circ[range]; circ[range[1]]], [thetas[range]; 0.2]
                by_rotations = propagate(gates, b, angles; min_abs_coeff=0.0)
                @test maxdifference(by_rotations, propagate([LookupGate(gates, angles)], b; min_abs_coeff=0.0)) < 1e-12
            end
        end

        # gates on the two sites of a bond of the Hubbard model in one
        gates = [FermionicRotation(:hopup, [1, 2]), FermionicRotation(:hopdn, [1, 2]), FermionicRotation(:nupndn, 1), FermionicRotation(:nupndn, 2)]
        angles = [-0.1, -0.1, 0.3, 0.3]
        for b in backends(random_msum(3, true, 40))
            @test maxdifference(propagate(gates, b, angles; min_abs_coeff=0.0), propagate([LookupGate(gates, angles)], b; min_abs_coeff=0.0)) < 1e-12
        end

        # the identity commutes with every string
        for b in backends(random_msum(3, true, 10))
            @test agreeclosely(b, propagate([LookupGate(MajoranaRotation(UInt8(0)), 0.3)], b))
        end

        # complex coefficients, and the gate applied without merging
        csum = random_even_msum(nf, 30; complexcoeffs=true)
        gate = LookupGate(circ[1:3], thetas[1:3])
        for b in backends(csum)
            @test maxdifference(propagate(circ[1:3], b, thetas[1:3]; min_abs_coeff=0.0), propagate([gate], b; min_abs_coeff=0.0)) < 1e-12
            prop_cache = PropagationCache(deepcopy(b))
            applytoall!(gate, prop_cache)
            merge!(prop_cache)
            @test maxdifference(propagate([gate], b; min_abs_coeff=0.0), activesum(prop_cache)) < 1e-12
        end
    end

    @testset "every backend under every truncation" begin
        N = 6
        circ, thetas = hubbard_layer(bricklayertopology(N), N)
        circ, thetas = repeat(circ, 2), repeat(thetas, 2)
        lookups = lookupcircuit(circ, thetas)
        obs = MajoranaSum(N, :nupndn, 3)

        for min_abs_coeff in (0.0, 1e-4), max_weight in (Inf, 4, 6), max_unpaired in (Inf, 2, 4)
            by_rotations = propagate(circ, obs, thetas; min_abs_coeff, max_weight, max_unpaired, truncate_each_mr=false)
            @test length(by_rotations) > 1
            for result in propagateall(lookups, obs, nothing; min_abs_coeff, max_weight, max_unpaired)
                @test min_abs_coeff > 0 ? agreeclosely(by_rotations, result) : maxdifference(by_rotations, result) < 1e-12
            end
        end

        customtruncfunc = (mstr, coeff) -> get_weight(mstr) == 4 && abs(coeff) < 1e-2
        unpaired_mask = create_unpaired_mask(2N)
        by_rotations = propagate(circ, obs, thetas; min_abs_coeff=1e-5, max_unpaired=4, unpaired_mask, customtruncfunc, truncate_each_mr=false)
        for result in propagateall(lookups, obs, nothing; min_abs_coeff=1e-5, max_unpaired=4, unpaired_mask, customtruncfunc)
            @test agreeclosely(by_rotations, result)
        end

        # wide strings, held in NTupleIntegers of three words
        circ40, thetas40 = hubbard_layer(bricklayertopology(40), 40)
        circ40, thetas40 = repeat(circ40, 2), repeat(thetas40, 2)
        obs40 = MajoranaSum(40, :nupndn, 20)
        @test MajoranaPropagation.termtype(obs40) <: NTupleInteger
        by_rotations = propagate(circ40, obs40, thetas40; min_abs_coeff=1e-5, max_unpaired=4, truncate_each_mr=false)
        for result in propagateall(lookupcircuit(circ40, thetas40), obs40, nothing; min_abs_coeff=1e-5, max_unpaired=4)
            @test agreeclosely(by_rotations, result)
        end

        # gates on one, on two and on all three of the words, of which the column of a string is read
        for gate in (FermionicRotation(:hopup, [1, 2]), FermionicRotation(:hopdn, [16, 17]), FermionicRotation(:hopup, [3, 38]),
            MajoranaRotation(MajoranaString(80, [3, 4, 70, 150])))

            lookup = LookupGate(gate, 0.3)
            @test lookuprule(lookup, obs40).window isa (gate isa MajoranaRotation ? Nothing : gate.sites == [1, 2] ? Int : NTuple{2,Int})
            for b in backends(random_msum(40, true, 200))
                @test maxdifference(propagate([gate], b, [0.3]; min_abs_coeff=0.0), propagate([lookup], b; min_abs_coeff=0.0)) < 1e-13
            end
        end
        for b in backends(random_msum(20, true, 200)), gate in (FermionicRotation(:hopup, [1, 2]), FermionicRotation(:hopup, [1, 20]))
            @test maxdifference(propagate([gate], b, [0.3]; min_abs_coeff=0.0), propagate([LookupGate(gate, 0.3)], b; min_abs_coeff=0.0)) < 1e-13
        end
    end

    @testset "strings sorted in by XOR passes" begin
        # a sum that several tasks work on
        N = 20
        topo = rectangletopology(5, 4)
        circ, thetas = hubbard_layer(topo, N)
        circ, thetas = repeat(circ, 4), repeat(thetas, 4)
        lookups = lookupcircuit(circ, thetas)
        vobs = VectorMajoranaSum(MajoranaSum(N, :nupndn, 10))
        by_rotations = propagate(circ, vobs, thetas; min_abs_coeff=1e-6, truncate_each_mr=false)
        @test length(by_rotations) > 16384
        for b in (vobs, MultiMajoranaSum(vobs, 1), MultiMajoranaSum(vobs, 8)), thread in (true, false)
            @test agreeclosely(by_rotations, propagate(lookups, b; min_abs_coeff=1e-6, thread))
        end

        # the gates of the model sort by XOR passes wherever they are, with one, two and four groups of bits
        for gate in lookups
            plans = MajoranaPropagation._blockplans(lookuprule(gate, vobs), sortedcache(vobs), true, 1000)
            @test length(plans) == 3 && all(plan -> length(plan) <= 4, plans)
        end

        # one gate on a sorted sum: the result is sorted and the same, to the bit, from the array and from its zones;
        # blocks of an odd and an even number of passes, and as many strings as it takes for either
        large = VectorMajoranaSum(by_rotations)
        for n_terms in (20, 100, 5_000, length(large)), gate in (FermionicRotation(:hopup, [1, 2]), FermionicRotation(:hopdn, [3, 14]),
            FermionicRotation(:nupndn, 10), MajoranaRotation(MajoranaString(2N, [1, 3, 37, 38])))

            msum = VectorMajoranaSum(N, true, terms(large)[1:n_terms], coefficients(large)[1:n_terms])
            lookup = LookupGate(gate, 0.3)
            results = map((msum, MultiMajoranaSum(msum, 1), MultiMajoranaSum(msum, 4))) do b
                prop_cache = sortedcache(b)
                applymergetruncate!(lookup, prop_cache; min_abs_coeff=0.0)
                return prop_cache
            end
            vector_result = first(results)
            @test sortedprefix(mainsum(vector_result)) == activesize(vector_result)
            @test issorted(activeterms(vector_result); lt=<) && allunique(activeterms(vector_result))
            @test maxdifference(propagate([gate], msum, [0.3]; min_abs_coeff=0.0), activesum(vector_result)) < 1e-13
            # the few strings of a short tail are merged by comparison, which may add equal strings up in another order
            @test all(agreeclosely(result, activesum(vector_result)) for result in results[2:3])
            @test n_terms < 1000 || all(termdict(result) == termdict(activesum(vector_result)) for result in results[2:3])
        end

        # strings that are not sorted, and cumulative strings spread over too many groups of bits, are merged by comparison
        shuffled = randperm(lookup_rng, 5_000)
        unsorted = VectorMajoranaSum(N, true, terms(large)[shuffled], coefficients(large)[shuffled])
        spread = MajoranaRotation(MajoranaString(2N, [1, 11, 21, 31, 41, 51, 61, 71]))
        @test isnothing(MajoranaPropagation._blockplans(lookuprule(LookupGate(spread, 0.3), large), sortedcache(large), true, 1000))
        for gate in (FermionicRotation(:hopup, [1, 2]), spread), b in (unsorted, MultiMajoranaSum(unsorted, 4))
            @test maxdifference(propagate([gate], b, [0.3]; min_abs_coeff=0.0), propagate([LookupGate(gate, 0.3)], b; min_abs_coeff=0.0)) < 1e-13
            prop_cache = PropagationCache(deepcopy(b))
            applymergetruncate!(LookupGate(gate, 0.3), prop_cache; min_abs_coeff=0.0)
            applymergetruncate!(LookupGate(gate, -0.3), prop_cache; min_abs_coeff=1e-12)
            @test agreeclosely(b, prop_cache)
        end
    end

    @testset "layers" begin
        N = 6
        circ, thetas = hubbard_layer(bricklayertopology(N), N)
        circ, thetas = repeat(circ, 2), repeat(thetas, 2)
        lookups = lookupcircuit(circ, thetas)
        obs = MajoranaSum(N, :nupndn, 3)

        layered = torotationlayers(lookups)
        rotation_layers, rotation_thetas = torotationlayers(circ, thetas)
        @test countparameters(layered) == 0
        @test [gate isa GateLayer for gate in layered] == [gate isa GateLayer for gate in rotation_layers]
        @test count(gate -> gate isa GateLayer, layered) == 6

        classplan(msum, layer) = MajoranaPropagation._classplan(layer, PropagationCache(msum), Float64[], nothing)
        for b in backends(obs)
            @test all(!isnothing(classplan(b, gate)) for gate in layered if gate isa GateLayer)
            for min_abs_coeff in (0.0, 1e-4), max_unpaired in (Inf, 2)
                # in a class, a gate is its rotations, which truncate after the last of them
                by_layers = propagate(layered, b; min_abs_coeff, max_unpaired)
                @test termdict(by_layers) == termdict(propagate(rotation_layers, b, rotation_thetas; min_abs_coeff, max_unpaired, truncate_each_mr=false))
                by_gates = propagate(lookups, b; min_abs_coeff, max_unpaired)
                @test min_abs_coeff > 0 ? agreeclosely(by_layers, by_gates) : maxdifference(by_layers, by_gates) < 1e-12
            end
        end

        # layers with both, whose parameters are those of the rotations
        mixed, mixed_thetas = Any[], Float64[]
        for (k, (gate, theta)) in enumerate(zip(circ, thetas))
            if iseven(k)
                push!(mixed, LookupGate(gate, theta))
            else
                push!(mixed, gate)
                push!(mixed_thetas, theta)
            end
        end
        mixed_layers, mixed_layer_thetas = torotationlayers(mixed, mixed_thetas)
        @test any(gate -> gate isa GateLayer && 0 < countparameters(gate) < length(gate.gates), mixed_layers)
        for b in backends(obs)
            @test agreeclosely(propagate(circ, b, thetas; min_abs_coeff=1e-5, truncate_each_mr=false),
                propagate(mixed_layers, b, mixed_layer_thetas; min_abs_coeff=1e-5, truncate_each_mr=false))
        end

        # gates whose own rotations do not commute, on different bonds
        bond(i) = LookupGate([FermionicRotation(:hopup, [i, i + 1]), FermionicRotation(:hopdn, [i, i + 1]), FermionicRotation(:nupndn, i)], [0.1, 0.1, 0.4])
        bonds = [bond(1), bond(3), bond(5)]
        @test MajoranaPropagation.PauliPropagation.commutes(bonds[1], bonds[2]) && !MajoranaPropagation.PauliPropagation.commutes(bond(1), bond(2))
        layer = only(torotationlayers(bonds))
        @test layer isa GateLayer && isnothing(classplan(obs, layer))
        for b in backends(obs)
            @test agreeclosely(propagate(bonds, b; min_abs_coeff=1e-5), propagate([layer], b; min_abs_coeff=1e-5))
        end
    end

    @testset "the table" begin
        sizes(gate) = (length(gate.kept), length(gate.branch_masks))
        for theta in (0.1, 1.0, -2.0)
            @test sizes(LookupGate(FermionicRotation(:nup, 2), theta)) == (2, 1)
            @test sizes(LookupGate(FermionicRotation(:hopup, [1, 4]), theta)) == (4, 3)
            @test sizes(LookupGate(FermionicRotation(:nupndn, 2), theta)) == (4, 3)
        end
        for (n_sites, gates) in ((4, spinless_gates), (3, spinful_gates)), (symbol, sites) in gates
            gate = LookupGate(FermionicRotation(symbol, sites), 0.3)
            # strings that commute with all rotations are left alone, and a column keeps the norm
            @test gate.kept[1] == 1 && gate.offsets[2] == 1
            @test all(gate.kept[k]^2 + sum(abs2(gate.entries[e].coeff) for e in gate.offsets[k]:gate.offsets[k+1]-1; init=0.0) ≈ 1 for k in eachindex(gate.kept))
            @test allunique(gate.branch_masks) && all(mask -> !iszero(mask) && iseven(get_weight(mask)), gate.branch_masks)
        end

        @test LookupGate(FermionicRotation(:nup, 2), 0.1) isa MajoranaPropagation.StaticGate
        @test_throws ArgumentError LookupGate([], [])
        @test_throws ArgumentError LookupGate([FermionicRotation(:nup, 2)], [0.1, 0.2])
        @test_throws ArgumentError LookupGate(ImaginaryFermionicRotation(:nup, 2), 0.1)
        # more independent generators than a table has room for
        @test_throws ArgumentError LookupGate([FermionicRotation(:n, i) for i in 1:9], fill(0.1, 9))
        # coefficients that track frequencies
        @test_throws ArgumentError propagate([LookupGate(FermionicRotation(:hopup, [1, 2]), 0.1)], MajoranaSum(3, :nup, 1); max_freq=4)
    end
end
