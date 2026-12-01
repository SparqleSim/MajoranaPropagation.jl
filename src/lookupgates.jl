###
##
# Lookup gates: a sequence of Majorana rotations at fixed angles, applied to a Majorana sum in one pass from a table.
# The rotations XOR a string with some of their generators, one after the other, so whatever they make of a string `ms`
# is `ms ⊻ c`, with `c` one of a few cumulative strings of the gate. Which of them a string is XORed with, and with what
# coefficients, depends on the string through the rotations that it anticommutes with, that is through the parities of
# the Majoranas that it shares with the generators. The parities with a basis of the generators pick the column of the
# table. What is left is the sign of the product of the string with `c`, for which the whole string is read.
#
# On an array, the strings made by one cumulative string `c` are `ms ⊻ c` of an ascending run, so they are kept in one
# block per cumulative string, and PropagationBase's XOR passes (its Merge/xortailmerge.jl) sort every block without
# comparing strings. The sorted blocks are folded into one tail, which is merged into the sum.
##
###


### The gate and its table

# one entry of a column: the string is XORed with the cumulative string number `branch`, and its coefficient times
# `coeff` gets the sign of the product, which counts the self parity of the string if `counts_self_parity`
struct _LookupEntry
    branch::Int
    coeff::Float64
    counts_self_parity::Bool
end

# more independent generators than this make a table of more columns than a gate on a few sites has
const _MAX_LOOKUP_GENERATORS = 8

# coefficients below this are what cancelling paths leave behind
const _LOOKUP_ATOL = 1e-14

"""
    LookupGate(gate::Union{MajoranaRotation,FermionicRotation}, theta::Real)
    LookupGate(gates, thetas)

Gate that applies a `MajoranaRotation` or `FermionicRotation` by the angle `theta`, or a sequence of them in circuit order by the angles `thetas`, in one pass over the Majorana sum.
The untruncated action of all Majorana rotations is recorded once in a table, so the gate takes no parameter when a circuit is propagated.
It truncates once after the whole gate, as a `FermionicRotation` does with `truncate_each_mr=false`, whose result it reproduces.
Coefficients must be numbers: a `MajoranaFrequencyTracker` cannot follow the rotations of the table.

```julia
circuit = [LookupGate(gate, theta) for (gate, theta) in zip(gates, thetas)]
propagate(circuit, msum)
```
"""
struct LookupGate{TT<:Integer} <: StaticGate
    # the recorded rotations with their angles, in the order in which they are applied in the Heisenberg picture
    rotations::Vector{MajoranaRotation{TT}}
    angles::Vector{Float64}

    # the basis of the generators whose shared parities with a string give the bits of its column
    syndrome_masks::Vector{TT}
    # the cumulative strings, and what `compute_parity_bits_and_shift` makes of them
    branch_masks::Vector{TT}
    branch_parities::Vector{TT}

    # for every column, the factor on the coefficient of the string itself, and the range of its entries
    kept::Vector{Float64}
    offsets::Vector{Int}
    entries::Vector{_LookupEntry}
end

LookupGate(gate::Gate, theta::Real) = LookupGate([gate], [theta])

function LookupGate(gates, thetas)
    if length(gates) == 0 || length(gates) != length(thetas)
        throw(ArgumentError("a lookup gate takes one angle per gate and at least one gate, got $(length(gates)) gates and $(length(thetas)) angles."))
    end

    recorded = Tuple{MajoranaRotation,Float64}[]
    for (gate, theta) in zip(reverse(gates), reverse(thetas))
        append!(recorded, _recordedrotations(gate, theta))
    end
    # the identity commutes with every string
    filter!(((rotation, _),) -> !iszero(rotation.ms_int), recorded)

    n_majoranas = maximum(((rotation, _),) -> maximum(_majoranaindices(rotation.ms_int)), recorded; init=1)
    nf = cld(n_majoranas, 2)
    TT = getinttype(nf)
    rotations = MajoranaRotation{TT}[MajoranaRotation(convert(TT, rotation.ms_int)) for (rotation, _) in recorded]
    return _tabulate(rotations, Float64[angle for (_, angle) in recorded], nf)
end

# the Majorana rotations of a gate with their angles, in the order in which the gate applies them
_recordedrotations(gate::MajoranaRotation, theta) = [(gate, Float64(theta))]

function _recordedrotations(gate::FermionicRotation, theta)
    rotations, coeffs, _ = getmajoranarotations(gate, maximum(gate.sites))
    # multiply coefficient by 2 since `::MajoranaRotation` implements exp(-i * theta/2 * mstring)
    return [(rotation, Float64(theta * coeff * 2.0)) for (rotation, coeff) in zip(rotations, coeffs)]
end

_recordedrotations(gate, theta) =
    throw(ArgumentError("a lookup gate is made of `MajoranaRotation`s and `FermionicRotation`s, got a $(typeof(gate))."))

# The table of `rotations`, applied in their order. In the reduced echelon basis of the generators, the pivot bit of a
# basis vector is in no other, so that the pivot bits picked by the bits of a column make a string of that column. The
# rotations propagate it untruncated, and every string that comes out is the string XOR a cumulative string.
function _tabulate(rotations::Vector{MajoranaRotation{TT}}, angles::Vector{Float64}, nf::Int) where {TT}
    pivots, reductions = PropagationBase._echelonbasis(TT[rotation.ms_int for rotation in rotations])
    positions = PropagationBase._bitpositions(pivots)
    rank = length(positions)
    if rank > _MAX_LOOKUP_GENERATORS
        throw(ArgumentError("a lookup gate takes up to $_MAX_LOOKUP_GENERATORS independent generators, got $rank; split the gate."))
    end
    syndrome_masks = TT[reductions[position+1] ⊻ (one(TT) << position) for position in positions]

    columns = [_recordcolumn(rotations, angles, _bitonesat(TT, positions[isodd.(column .>> (0:rank-1))] .+ 1), nf) for column in 0:2^rank-1]
    cumulative_strings(recorded) = [ms ⊻ recorded.string for (ms, _) in recorded.image]
    branch_masks = sort!(filter!(!iszero, unique(reduce(vcat, map(cumulative_strings, columns)))); lt=<)
    branch_parities = TT[compute_parity_bits_and_shift(mask, 2 * nf) for mask in branch_masks]

    kept = Float64[]
    offsets = Int[1]
    entries = _LookupEntry[]
    for recorded in columns
        ms = recorded.string
        push!(kept, get(recorded.image, ms, 0.0))
        for (branch, mask) in enumerate(branch_masks)
            if !haskey(recorded.image, ms ⊻ mask)
                continue
            end
            # the signs of `_rotationproduct_evengate` and `_rotationproduct_evengate_commuting`, up to what is the same
            # for all strings of the column
            counts_self_parity = isodd(omega_L_mult(mask) + !_commutes_evengate(ms, mask))
            sign = _lookupsign(ms, branch_parities[branch], counts_self_parity, omega_L_mult(ms))
            push!(entries, _LookupEntry(branch, sign * recorded.image[ms⊻mask], counts_self_parity))
        end
        push!(offsets, length(entries) + 1)
    end
    return LookupGate{TT}(rotations, angles, syndrome_masks, branch_masks, branch_parities, kept, offsets, entries)
end

# what the rotations make of the Majorana string `ms`, untruncated, as the string with the dictionary of its image
function _recordcolumn(rotations::Vector{MajoranaRotation{TT}}, angles, ms::TT, nf::Int) where {TT}
    prop_cache = PropagationCache(MajoranaSum(nf, false, Dict(ms => 1.0)))
    for (rotation, angle) in zip(rotations, angles)
        applymergetruncate!(rotation, prop_cache, angle; min_abs_coeff=0.0, thread=false)
    end
    image = filter(((_, coeff),) -> abs(coeff) >= _LOOKUP_ATOL, storage(mainsum(prop_cache)))
    return (string=ms, image=image)
end

# the sign of the product of `ms` with a cumulative string, up to a sign that is the same for all strings of a column
@inline function _lookupsign(ms, branch_parity, counts_self_parity::Bool, self_parity::Int)
    exponent = count_ones(ms & branch_parity) + (counts_self_parity & isodd(self_parity))
    return ifelse(iseven(exponent), 1, -1)
end

Base.show(io::IO, gate::LookupGate) =
    print(io, "LookupGate($(length(gate.rotations)) Majorana rotations, $(length(gate.kept)) columns, $(length(gate.branch_masks)) branches)")


### What the gate makes of a string

# an entry of the table for the strings of a sum, with the cumulative string of its branch
struct _LookupBranch{TT}
    mask::TT
    parity::TT
    coeff::Float64
    branch::Int
    counts_self_parity::Bool
end

# The table of a gate with its strings as those of a sum, for a pass that makes no string that `termdrop` rejects; what
# that does is as for `_dropproducts`. The column of a string is read from the `window` of 64-bit limbs that the gate
# acts on, which `syndrome_masks` are the bits of.
struct _LookupRule{TT,M<:Tuple,W,D}
    syndrome_masks::M
    window::W
    branch_masks::Vector{TT}
    kept::Vector{Float64}
    offsets::Vector{Int}
    branches::Vector{_LookupBranch{TT}}
    termdrop::D
end

function _LookupRule(gate::LookupGate, ::Type{TT}, termdrop) where {TT}
    syndrome_masks = convert(Vector{TT}, gate.syndrome_masks)
    window = _limbsof(reduce(|, syndrome_masks; init=zero(TT)))
    branch_masks = convert(Vector{TT}, gate.branch_masks)
    branches = _LookupBranch{TT}[_LookupBranch(branch_masks[entry.branch], convert(TT, gate.branch_parities[entry.branch]), entry.coeff, entry.branch, entry.counts_self_parity)
                                 for entry in gate.entries]
    return _LookupRule(Tuple([_inwindow(mask, window) for mask in syndrome_masks]), window, branch_masks, gate.kept, gate.offsets, branches, termdrop)
end

# the limbs of a string that `mask` is on: one, the two that PropagationBase reads as one window, or `nothing` for a
# string that is read whole
function _limbsof(mask)
    limbs = PropagationBase._limbs(mask)
    if length(limbs) > 1 && count(!iszero, limbs) == 1
        return findfirst(!iszero, limbs)::Int
    end
    return PropagationBase.limbspan(mask)
end

@inline _inwindow(ms, limb::Int) = PropagationBase._limbs(ms)[limb]
@inline _inwindow(ms, limbs::NTuple{2,Int}) = PropagationBase.limbwindow(ms, limbs)
@inline _inwindow(ms, ::Nothing) = ms

# the column of the string, counted from one; the gate leaves the strings of the first alone
@inline function _column(rule::_LookupRule{TT,M}, ms::TT) where {TT,M}
    ms_in_window = _inwindow(ms, rule.window)
    bits = ntuple(k -> (count_ones(ms_in_window & rule.syndrome_masks[k]) & 1) << (k - 1), Val(fieldcount(M)))
    return reduce(|, bits; init=0) + 1
end

@inline _isdropped(::Nothing, ms) = false
@inline _isdropped(termdrop::D, ms) where {D} = @inline termdrop(ms)

# Calls `f(branch, new_ms, new_coeff)` for every string that the string `ms` of `column` with the coefficient `coeff`
# branches into.
@inline function _eachbranch(f::F, rule::_LookupRule, ms, coeff, column::Int) where {F}
    self_parity = omega_L_mult(ms)
    @inbounds for index in rule.offsets[column]:rule.offsets[column+1]-1
        entry = rule.branches[index]
        new_ms = ms ⊻ entry.mask
        if !_isdropped(rule.termdrop, new_ms)
            f(entry.branch, new_ms, coeff * (entry.coeff * _lookupsign(ms, entry.parity, entry.counts_self_parity, self_parity)))
        end
    end
    return
end

function PropagationBase.apply(gate::LookupGate, ms::TT, coeff; kwargs...) where {TT<:Integer}
    return _lookuppairs(_LookupRule(gate, TT, nothing), ms, coeff)
end

# the strings with their coefficients that a string becomes, for the storages without a pass of their own
function _lookuppairs(rule::_LookupRule, ms, coeff)
    column = _column(rule, ms)
    pairs = [(ms, coeff * rule.kept[column])]
    _eachbranch((_, new_ms, new_coeff) -> push!(pairs, (new_ms, new_coeff)), rule, ms, coeff, column)
    return pairs
end


### Applying the gate

function PropagationBase.applymergetruncate!(gate::LookupGate, prop_cache::AbstractMajoranaPropagationCache; thread::Bool=true, kwargs...)
    if !(coefftype(prop_cache) <: Number)
        throw(ArgumentError("a LookupGate applies to coefficients that are numbers, got $(coefftype(prop_cache)); use the rotations it was made of."))
    end
    truncfunc, termdrop = _truncfuncs(prop_cache; thread, kwargs...)
    _lookupstep!(StorageType(prop_cache), _LookupRule(gate, termtype(prop_cache), termdrop), truncfunc, prop_cache; thread)
    return prop_cache
end

# any storage without a pass of its own
_lookupstep!(::StorageType, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F} =
    _lookupflatmap!(rule, truncfunc, prop_cache; thread)

function _lookupflatmap!(rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    flatmap!((ms, coeff) -> _lookuppairs(rule, ms, coeff), prop_cache; thread)
    return mergeandtruncate!(truncfunc, prop_cache; thread)
end


### Dictionaries

function _lookupstep!(::PropagationBase.DictStorage, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    PropagationBase._checkauxempty(prop_cache)
    _branchdict!(rule, mainsum(prop_cache), auxsum(prop_cache))
    return mergeandtruncate!(truncfunc, prop_cache; thread)
end

# the coefficients are rescaled in place, and the strings made go to `new_msum`
function _branchdict!(rule::_LookupRule, msum, new_msum)
    function branch!(ms, coeff)
        column = _column(rule, ms)
        if column == 1
            return coeff
        end
        _eachbranch((_, new_ms, new_coeff) -> push!(new_msum, new_ms, new_coeff), rule, ms, coeff, column)
        return coeff * rule.kept[column]
    end
    return mapcoeffsbypair!(branch!, msum; thread=false)
end


### Arrays

# The strings that the gate makes are appended past the sum in one block per cumulative string, each in the order of
# their parents, so that the XOR passes of its cumulative string sort a block whose parents are sorted.
function _lookupstep!(::PropagationBase.ArrayStorage, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    if isempty(prop_cache)
        return prop_cache
    end
    if !PropagationBase._iscpuarray(prop_cache)
        return _lookupflatmap!(rule, truncfunc, prop_cache; thread)
    end

    n_sorted, n_old = PropagationBase._sortedandactive(prop_cache)
    counts, task_partitioner = _countblocks(rule, prop_cache, n_old; thread)
    block_starts = PropagationBase._offsetsfromcounts(vec(sum(counts; dims=2)))
    n_tail = block_starts[end] - 1
    plans = _blockplans(rule, prop_cache, n_sorted == n_old, n_tail)

    # room for the strings, and for the copy of them that they are sorted with
    PropagationBase._ensurecapacity!(prop_cache, n_old + 2 * n_tail)
    setactivesize!(prop_cache, n_old + n_tail)
    _writeblocks!(rule, prop_cache, n_old, block_starts, counts, task_partitioner, plans)
    if isnothing(plans)
        return mergeandtruncate!(truncfunc, prop_cache; thread)
    end

    tail_terms, tail_coeffs, scratch_terms, scratch_coeffs = _tailandscratch(prop_cache, n_old)
    for (branch, plan) in enumerate(plans)
        block = block_starts[branch]:block_starts[branch+1]-1
        tail = view(tail_terms, block), view(tail_coeffs, block)
        scratch = view(scratch_terms, block), view(scratch_coeffs, block)
        if isempty(block)
            continue
        elseif iseven(length(plan))
            PropagationBase._xorsorttail!(plan, tail..., scratch...; thread)
        else
            PropagationBase._xorsorttail!(plan, scratch..., tail...; thread)
        end
    end
    return _mergeblocks!(truncfunc, prop_cache, n_old, block_starts; thread)
end

# how many strings every task makes for every block, so that a block holds those of one task after the other
function _countblocks(rule::_LookupRule, prop_cache, n_old::Int; thread::Bool=true)
    main_terms, main_coeffs, _, _ = PropagationBase._mainauxarrays(prop_cache)
    task_partitioner, n_tasks = PropagationBase._preparetasks(n_old, thread)
    counts = Matrix{Int}(undef, length(rule.branch_masks), n_tasks)
    function count_strings!(task_id)
        chunk = task_partitioner[task_id]
        counts[:, task_id] = _countstrings(rule, main_terms, main_coeffs, chunk.start, chunk.stop)
    end
    PropagationBase._eachtask(count_strings!, n_tasks)
    return counts, task_partitioner
end

# The strings that terms[lo:hi] branch into, by branch. A string makes all of the entries of its column, so it is enough
# to count the strings of every column. They are counted in turns in a few tables, since one counter that most strings
# share would have every string wait for the one before it.
function _countstrings(rule::_LookupRule{<:Any,<:Tuple,<:Any,Nothing}, terms, coeffs, lo::Int, hi::Int)
    column_counts = zeros(Int, length(rule.kept), 4)
    @inbounds for ii in lo:hi
        column_counts[_column(rule, terms[ii]), (ii&3)+1] += 1
    end
    counts = zeros(Int, length(rule.branch_masks))
    for column in eachindex(rule.kept), index in rule.offsets[column]:rule.offsets[column+1]-1
        counts[rule.branches[index].branch] += sum(view(column_counts, column, :))
    end
    return counts
end

# unless some of them are dropped
function _countstrings(rule::_LookupRule, terms, coeffs, lo::Int, hi::Int)
    counts = zeros(Int, length(rule.branch_masks))
    _lookupwalk!(nothing, counts, rule, terms, coeffs, lo, hi, Val(false))
    return counts
end

# Writes the blocks past the first `n_old` strings, or a block that an odd number of XOR passes sorts into the scratch
# of the tail, where it is sorted from, so that the last pass of every block leaves it in the tail.
function _writeblocks!(rule::_LookupRule, prop_cache, n_old::Int, block_starts, counts, task_partitioner, plans)
    main_terms, main_coeffs, aux_terms, aux_coeffs = PropagationBase._mainauxarrays(prop_cache)
    n_new = activesize(prop_cache)
    n_branches, n_tasks = size(counts)

    from_scratch = [!isnothing(plans) && isodd(length(plans[branch])) for branch in 1:n_branches]
    blocks = [is_scratch ? (aux_terms, aux_coeffs) : (main_terms, main_coeffs) for is_scratch in from_scratch]
    # the position before the first string of every task in a block
    cursors = cumsum(counts; dims=2) .- counts .+ block_starts[1:n_branches] .- 1 .+ ifelse.(from_scratch, n_new, n_old)

    function write_strings!(task_id)
        chunk = task_partitioner[task_id]
        _lookupwalk!(blocks, cursors[:, task_id], rule, main_terms, main_coeffs, chunk.start, chunk.stop, Val(true))
    end
    PropagationBase._eachtask(write_strings!, n_tasks)
    return
end

# Walks terms[lo:hi] under the rule. A string keeps its place and gets its new coefficient, and every string it makes
# goes to `output` as the string number `cursors[branch] += 1` of its branch. A dry run (`DoWrite` false) only counts.
@inline function _lookupwalk!(output, cursors, rule::_LookupRule, terms, coeffs, lo::Int, hi::Int, ::Val{DoWrite}) where {DoWrite}
    @inbounds for ii in lo:hi
        ms = terms[ii]
        column = _column(rule, ms)
        if column == 1
            continue
        end
        coeff = coeffs[ii]
        if DoWrite
            coeffs[ii] = coeff * rule.kept[column]
        end
        _eachbranch(rule, ms, coeff, column) do branch, new_ms, new_coeff
            position = (@inbounds cursors[branch] += 1)
            if DoWrite
                _putstring!(output, branch, position, new_ms, new_coeff)
            end
        end
    end
    return
end

# the blocks of a sum, as arrays with room for what was counted
@inline function _putstring!(blocks::Vector{<:Tuple}, branch::Int, position::Int, ms, coeff)
    @inbounds block_terms, block_coeffs = blocks[branch]
    @inbounds block_terms[position] = ms
    @inbounds block_coeffs[position] = coeff
    return
end


### Sums split over zones

# A cumulative string sends all strings of a zone to one other zone. Every zone branches into a box per cumulative
# string, whatever zone owns it, and every zone then takes one box per cumulative string as the blocks of its tail.
function _lookupstep!(::MultiSumStorage, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    PropagationBase._checkauxempty(prop_cache)
    return _lookupstepzones!(zonestorage(prop_cache), rule, truncfunc, prop_cache; thread)
end

function _lookupstepzones!(::StorageType, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    branch_zone!(zone_id) = _branchdict!(rule, mainsum(zonecaches(prop_cache)[zone_id]), outboxes(prop_cache)[zone_id])
    PropagationBase._eachzone(branch_zone!, prop_cache, thread)
    return mergeandtruncate!(truncfunc, prop_cache; thread)
end

function _lookupstepzones!(zone_storage::PropagationBase.ArrayStorage, rule::_LookupRule, truncfunc::F, prop_cache; thread::Bool=true) where {F}
    # a box is sorted as the zone that filled it was
    all_sorted = all(PropagationBase._sortedzones(zone_storage, prop_cache))

    box_lengths = Vector{Vector{Int}}(undef, nzones(prop_cache))
    function branch_zone!(zone_id)
        zonecache = zonecaches(prop_cache)[zone_id]
        main_terms, main_coeffs, _, _ = PropagationBase._mainauxarrays(zonecache)
        cursors = zeros(Int, length(rule.branch_masks))
        _lookupwalk!(_branchboxes!(prop_cache, zone_id, length(cursors)), cursors, rule, main_terms, main_coeffs, 1, activesize(zonecache), Val(true))
        box_lengths[zone_id] = cursors
    end
    PropagationBase._eachzone(branch_zone!, prop_cache, thread)

    merge_boxes!(owner) = _mergeboxes!(rule, truncfunc, prop_cache, owner, box_lengths, all_sorted)
    PropagationBase._eachzone(merge_boxes!, prop_cache, thread)
    return PropagationBase._syncsums!(prop_cache)
end

# the boxes of a zone, which grow as they fill and keep their room from gate to gate
@inline function _putstring!(boxes::Vector{<:VectorMajoranaSum}, branch::Int, position::Int, ms, coeff)
    box = @inbounds boxes[branch]
    if position > length(box.terms)
        resize!(box, max(2 * position, 1024))
    end
    @inbounds box.terms[position] = ms
    @inbounds box.coeffs[position] = coeff
    return
end

# Zone `owner` takes its blocks from the boxes of the zones that the cumulative strings map onto it. The first XOR pass
# reads a block where it is in its box, and the last leaves it in the tail.
function _mergeboxes!(rule::_LookupRule, truncfunc::F, prop_cache, owner::Int, box_lengths, all_sorted::Bool) where {F}
    zonecache = zonecaches(prop_cache)[owner]
    n_old = activesize(zonecache)
    sources = Int[PropagationBase._xortarget(zonemap(prop_cache), owner, mask) for mask in rule.branch_masks]
    block_starts = PropagationBase._offsetsfromcounts(Int[box_lengths[source][branch] for (branch, source) in enumerate(sources)])
    n_tail = block_starts[end] - 1
    plans = _blockplans(rule, zonecache, all_sorted, n_tail)

    # room for the strings, and for the copy of them that they are sorted with
    PropagationBase._ensurecapacity!(zonecache, n_old + 2 * n_tail)
    setactivesize!(zonecache, n_old + n_tail)

    tail_terms, tail_coeffs, scratch_terms, scratch_coeffs = _tailandscratch(zonecache, n_old)
    for (branch, source) in enumerate(sources)
        block = block_starts[branch]:block_starts[branch+1]-1
        box_sum = prop_cache.branchboxes[source][branch]
        box = view(box_sum.terms, 1:length(block)), view(box_sum.coeffs, 1:length(block))
        tail = view(tail_terms, block), view(tail_coeffs, block)
        if isempty(block)
            continue
        elseif isnothing(plans)
            foreach(copyto!, tail, box)
            continue
        end

        plan = plans[branch]
        if isodd(length(plan))
            PropagationBase._xorsorttail!(plan, box..., tail...; thread=false)
        else
            scratch = view(scratch_terms, block), view(scratch_coeffs, block)
            PropagationBase._xorpass!(scratch..., box..., plan[end]...; thread=false)
            PropagationBase._xorsorttail!(view(plan, 1:length(plan)-1), scratch..., tail...; thread=false)
        end
    end

    if isnothing(plans)
        return mergeandtruncate!(truncfunc, zonecache; thread=false)
    end
    return _mergeblocks!(truncfunc, zonecache, n_old, block_starts; thread=false)
end


### Sorting and merging the blocks

# The XOR passes of every block, or `nothing` where the merge by comparison is the better or the only choice: parents
# that were not all sorted, a short tail, or a cumulative string spread over too many groups of bits.
function _blockplans(rule::_LookupRule, prop_cache, parents_sorted::Bool, n_tail::Int)
    if !parents_sorted || n_tail < PropagationBase._MIN_XOR_TAIL
        return nothing
    end
    plans = [PropagationBase._xorplan(mask, terms(mainsum(prop_cache))) for mask in rule.branch_masks]
    return any(isnothing, plans) ? nothing : plans
end

# the tail past the first `n_old` strings, and as much scratch
function _tailandscratch(prop_cache, n_old::Int)
    n_new = activesize(prop_cache)
    main_terms, main_coeffs, aux_terms, aux_coeffs = PropagationBase._mainauxarrays(prop_cache)
    scratch_terms, scratch_coeffs = PropagationBase._tailscratch(aux_terms, aux_coeffs, n_new, n_new - n_old, main_terms, main_coeffs)
    return view(main_terms, n_old+1:n_new), view(main_coeffs, n_old+1:n_new), scratch_terms, scratch_coeffs
end

# The sorted blocks of the tail, which start at `block_starts` past the first `n_old` strings, folded into one sorted
# tail that is merged with the sorted strings before it and truncated.
function _mergeblocks!(truncfunc::F, prop_cache, n_old::Int, block_starts; thread::Bool=true) where {F}
    blocks = [block_starts[branch]:block_starts[branch+1]-1 for branch in 1:length(block_starts)-1]
    sorted_terms, sorted_coeffs = _foldblocks!(_tailandscratch(prop_cache, n_old)..., blocks; thread)

    main_terms, main_coeffs, aux_terms, aux_coeffs = PropagationBase._mainauxarrays(prop_cache)
    return PropagationBase._mergesortedhead!(prop_cache, aux_terms, aux_coeffs, main_terms, main_coeffs, n_old,
        sorted_terms, sorted_coeffs, length(sorted_terms), truncfunc, thread, Val(true))
end

# Merges the sorted blocks in pairs until one is left, back and forth between `src` and `dst`, and returns it. Two blocks
# often hold the same strings, since those of a class under the gate are made from one another, so equal strings are
# combined as soon as they meet.
function _foldblocks!(src_terms, src_coeffs, dst_terms, dst_coeffs, blocks; thread::Bool=true)
    while length(blocks) > 1
        merged_blocks = UnitRange{Int}[]
        for pair in Iterators.partition(blocks, 2)
            # a block without a partner is merged with nothing
            lo = first(first(pair))
            n_merged = _mergepair!(dst_terms, dst_coeffs, lo, src_terms, src_coeffs, first(pair), length(pair) == 2 ? last(pair) : (1:0); thread)
            push!(merged_blocks, lo:lo+n_merged-1)
        end
        blocks = merged_blocks
        src_terms, src_coeffs, dst_terms, dst_coeffs = dst_terms, dst_coeffs, src_terms, src_coeffs
    end
    return view(src_terms, only(blocks)), view(src_coeffs, only(blocks))
end

# Merges two sorted blocks of `src` into `dst` from `lo` on and returns how many strings come out. As for the merge of a
# tail in PropagationBase, every task takes a range of one block and what belongs to it of the other, and counts what it
# makes before it writes it.
function _mergepair!(dst_terms, dst_coeffs, lo::Int, src_terms, src_coeffs, block::UnitRange{Int}, other::UnitRange{Int}; thread::Bool=true)
    if isempty(block)
        block, other = other, block
    end
    if isempty(block)
        return 0
    end

    merge!(write_pos, range, other_range, dowrite) = PropagationBase._tailmerge_write!(dst_terms, dst_coeffs, write_pos,
        src_terms, src_coeffs, first(range), last(range), src_terms, src_coeffs, first(other_range), last(other_range), nothing, dowrite, Val(true))
    task_partitioner, n_tasks = PropagationBase._preparetasks(length(block), thread)
    if n_tasks == 1
        return merge!(lo, block, other, Val(true))
    end

    other_starts = Vector{Int}(undef, n_tasks + 1)
    other_starts[1] = first(other)
    other_starts[n_tasks+1] = last(other) + 1
    for task_id in 1:n_tasks-1
        boundary = src_terms[block[task_partitioner[task_id].stop]]
        other_starts[task_id+1] = first(other) + searchsortedlast(view(src_terms, other), boundary)
    end
    ranges(task_id) = block[task_partitioner[task_id]], other_starts[task_id]:other_starts[task_id+1]-1

    counts = Vector{Int}(undef, n_tasks)
    count_merged!(task_id) = (counts[task_id] = merge!(lo, ranges(task_id)..., Val(false)))
    PropagationBase._eachtask(count_merged!, n_tasks)
    offsets = PropagationBase._offsetsfromcounts(counts)
    write_merged!(task_id) = merge!(lo + offsets[task_id] - 1, ranges(task_id)..., Val(true))
    PropagationBase._eachtask(write_merged!, n_tasks)
    return offsets[end] - 1
end
