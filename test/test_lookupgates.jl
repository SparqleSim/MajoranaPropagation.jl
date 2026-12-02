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
        @test agreeclosely(by_rotations, propagate(torotationlayers(lookups), vobs; min_abs_coeff=1e-6))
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

        lookupplan(msum, layer) = MajoranaPropagation._lookupclassplan(layer, PropagationCache(msum), zeros(countparameters(layer)), nothing)
        for b in backends(obs)
            @test all(all(lookupplan(b, gate).constant_columns) for gate in layered if gate isa GateLayer)
            for min_abs_coeff in (0.0, 1e-4), max_unpaired in (Inf, 2)
                by_layers = propagate(layered, b; min_abs_coeff, max_unpaired)
                by_rotations = propagate(rotation_layers, b, rotation_thetas; min_abs_coeff, max_unpaired, truncate_each_mr=false)
                @test maxdifference(by_layers, by_rotations) < 1e-12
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
        mixed_layer = first(gate for gate in mixed_layers if gate isa GateLayer && 0 < countparameters(gate) < length(gate.gates))
        @test isnothing(lookupplan(obs, mixed_layer))
        for b in backends(obs)
            @test agreeclosely(propagate(circ, b, thetas; min_abs_coeff=1e-5, truncate_each_mr=false),
                propagate(mixed_layers, b, mixed_layer_thetas; min_abs_coeff=1e-5, truncate_each_mr=false))
        end

        # gates whose own rotations do not commute, on different bonds
        bond(i) = LookupGate([FermionicRotation(:hopup, [i, i + 1]), FermionicRotation(:hopdn, [i, i + 1]), FermionicRotation(:nupndn, i)], [0.1, 0.1, 0.4])
        bonds = [bond(1), bond(3), bond(5)]
        @test MajoranaPropagation.PauliPropagation.commutes(bonds[1], bonds[2]) && !MajoranaPropagation.PauliPropagation.commutes(bond(1), bond(2))
        layer = only(torotationlayers(bonds))
        @test layer isa GateLayer && !any(lookupplan(obs, layer).constant_columns)
        for b in backends(obs)
            @test agreeclosely(propagate(bonds, b; min_abs_coeff=1e-5), propagate([layer], b; min_abs_coeff=1e-5))
        end
    end

    @testset "direct lookup classes" begin
        rotation(i, j) = MajoranaRotation(MajoranaString(cld(j, 2), [i, j]))
        lookupplan(msum, layer) = MajoranaPropagation._lookupclassplan(layer, PropagationCache(msum), Float64[], nothing)
        identity_gate = LookupGate(MajoranaRotation(UInt8(0)), 0.3)
        pairs = [rotation(1, 2), rotation(3, 4), rotation(5, 6)]

        # Four contributions of magnitude 0.4 per source: two destinations interfere constructively, two cancel.
        quartet = LookupGate(pairs[1:2], fill(pi / 4, 2))
        quartet_layer = only(torotationlayers([identity_gate, quartet]))
        pair_sum = MajoranaSum(3, false, Dict(UInt8(0x05) => 0.8, UInt8(0x06) => 0.8))
        plan = lookupplan(pair_sum, quartet_layer)
        @test count_ones(plan.pivots) == 2 && all(plan.constant_columns)
        @test isnothing(lookupplan(wrapcoefficients(pair_sum, MajoranaFrequencyTracker), quartet_layer))
        for b in backends(pair_sum)
            evolved = propagate([quartet_layer], b; min_abs_coeff=0.5)
            @test agreeclosely(evolved, propagate([quartet], b; min_abs_coeff=0.5))
            @test length(evolved) == 2 && all(c -> abs(c) ≈ 0.8, coefficients(evolved))
        end

        # The custom predicate sees each merged output and sees survivors again at both identity gates.
        filtered = deepcopy(pair_sum)
        MajoranaPropagation.add!(filtered, UInt8(0x15), 0.8)
        visits = Tuple{UInt8,Float64}[]
        function recordandtruncate(ms, coeff)
            push!(visits, (ms, coeff))
            return abs(coeff) < 0.5
        end
        gates = [identity_gate, identity_gate, quartet]
        kept = termdict(propagate(torotationlayers(gates), filtered; thread=false, min_abs_coeff=0.0, max_weight=2, customtruncfunc=recordandtruncate))
        @test length(kept) == 2 && length(visits) == 8
        @test all(((ms, _),) -> get_weight(ms) == 2, visits)
        @test all(count(==((ms, coeff)), visits) == 3 for (ms, coeff) in kept)
        @test count(((_, coeff),) -> abs(coeff) < 0.5, visits) == 2

        # An inactive pair is an identity gate on a class and still truncates at its gate boundary.
        split = LookupGate(first(pairs), pi / 4)
        inactive = LookupGate(last(pairs), 0.27)
        small = MajoranaSum(3, false, Dict(UInt8(1) => 0.45, UInt8(2) => 0.45))
        for gates in ([split, inactive], [inactive, split])
            by_gates = propagate(gates, small; min_abs_coeff=0.5)
            @test length(by_gates) == (first(gates) === split ? 0 : 1)
            @test termdict(propagate(torotationlayers(gates), small; min_abs_coeff=0.5)) == termdict(by_gates)
        end

        # The two source terms are in one class but have different syndromes against the 2,3 generator.
        fused = LookupGate([first(pairs), rotation(2, 3)], [0.31, -0.47])
        gates = [fused, inactive]
        layer = only(torotationlayers(gates))
        odd = MajoranaSum(3, false, Dict(UInt8(1) => 0.4+0.7im, UInt8(2) => -0.8+0.1im))
        @test lookupplan(odd, layer).constant_columns == [false, true]
        for b in backends(odd)
            # A second pass exercises reuse of the class scratch with complex coefficients.
            @test agreeclosely(propagate([layer, layer], b), propagate(repeat(gates, 2), b))
        end

        octet = LookupGate(pairs, fill(pi / 4, 3))
        octet_layer = only(torotationlayers([octet, identity_gate]))
        single = MajoranaSum(3, [1, 3, 5], false)
        evolved = propagate([octet_layer], single)
        @test count_ones(lookupplan(single, octet_layer).pivots) == 3
        @test length(evolved) == 8 && all(c -> abs(c) ≈ inv(sqrt(8)), coefficients(evolved))
        @test agreeclosely(evolved, propagate([octet], single))

        # The table rounds the vanishing cosine/sine at these angles to exactly zero.
        sign_gate = LookupGate(first(pairs), pi)
        sign_layer = only(torotationlayers([sign_gate, identity_gate]))
        input = MajoranaSum(3, false, Dict(UInt8(1) => 2.0, UInt8(4) => 3.0))
        @test iszero(lookupplan(input, sign_layer).pivots)
        swap = LookupGate(first(pairs), pi / 2)
        swap_layer = only(torotationlayers([swap, identity_gate]))
        for b in backends(input)
            @test termdict(propagate([sign_layer], b; min_abs_coeff=0.0)) == Dict(UInt8(1) => -2.0, UInt8(4) => 3.0)
            by_layer = termdict(propagate([swap_layer], b; min_abs_coeff=0.0))
            @test iszero(by_layer[UInt8(1)]) && abs(by_layer[UInt8(2)]) == 2.0
            @test by_layer == termdict(propagate([swap], b; min_abs_coeff=0.0))
        end

        # These odd terms differ at the 65th pivot and share all 64 lower pivot coordinates.
        nf = 65
        wide_gates = [LookupGate(rotation(2i-1, 2i), 0.37) for i in 1:nf]
        wide_layer = only(torotationlayers(wide_gates))
        wide = MajoranaSum(nf, false, Dict(MajoranaString(nf, [i]).gammas => c for (i, c) in ((1, 0.6), (129, 1.0), (130, -0.4))))
        @test count_ones(lookupplan(wide, wide_layer).pivots) == 65
        for b in backends(wide)
            by_layer = propagate([wide_layer], b)
            @test length(by_layer) == 4 && agreeclosely(by_layer, propagate(wide_gates, b))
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
