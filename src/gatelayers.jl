###
##
# Layers of commuting Majorana and fermionic rotations, applied in one pass over the sum, class by class, as
# PropagationBase applies a `GateLayer` of commuting gates (its Layers/classes.jl). A rotation acts on the Majorana
# strings that share an odd number of Majoranas with its even-weight generator, and flips the bits of the generator on
# them, so the generators are both the masks of the rotations and what PropagationBase's `PrecomputedLookup` finds the
# acting rotations of a string from. A fermionic rotation enters the pass as its Majorana rotations and truncates as it
# does on its own: after each of them, or, for the hoppings, only after its last. A layer of lookup gates uses their
# tables directly, grouping strings by the span of all their branch masks. In a mixed layer, a lookup gate enters the
# rotation pass as the Majorana rotations it recorded. Which gates of a circuit form a layer is decided by
# `torotationlayers` of PauliPropagation, from `qinds` and `commutes` below.
##
###

# The Majoranas a gate acts on, counted from one, which `GateLayer` and `torotationlayers` compare: gates on different Majoranas
# commute, since their generators have even weight.
PropagationBase.qinds(gate::Union{MajoranaRotation,ImaginaryMajoranaRotation}) = _majoranaindices(gate.ms_int)
PropagationBase.qinds(gate::Union{FermionicRotation,ImaginaryFermionicRotation}) = reduce(union, _generatorindices(gate); init=Int[])
PropagationBase.qinds(gate::LookupGate) = reduce(union, _generatorindices(gate); init=Int[])

# the Majoranas of every generator of a gate
_generatorindices(gate::Union{MajoranaRotation,ImaginaryMajoranaRotation}) = [_majoranaindices(gate.ms_int)]
_generatorindices(gate::Union{FermionicRotation,ImaginaryFermionicRotation}) =
    [_majoranaindices(ms) for (ms, _) in MajoranaSum(maximum(gate.sites), gate.symbol, gate.sites)]
_generatorindices(gate::LookupGate) = [_majoranaindices(rotation.ms_int) for rotation in gate.rotations]

_majoranaindices(bits) = PropagationBase._bitpositions(bits) .+ 1

# the rotations of this package, in real and in imaginary time, and the gates made of them
const _AnyRotation = Union{MajoranaRotation,FermionicRotation,ImaginaryMajoranaRotation,ImaginaryFermionicRotation,LookupGate}

# `torotationlayers` gathers the gates that PauliPropagation takes for rotations
PauliPropagation._isrotation(::_AnyRotation) = true

# Two rotations commute if every generator of one shares an even number of Majoranas with every generator of the other,
# which `torotationlayers` asks of gates that share Majoranas.
PauliPropagation.commutes(gate_a::_AnyRotation, gate_b::_AnyRotation) =
    all(iseven(length(intersect(a, b))) for a in _generatorindices(gate_a), b in _generatorindices(gate_b))

"""
    applymergetruncate!(layer::GateLayer, prop_cache::AbstractMajoranaPropagationCache, thetas; truncate_each_mr=nothing, thread=true, kwargs...)

Apply a layer of commuting `MajoranaRotation`s, `FermionicRotation`s and `LookupGate`s in one pass over the Majorana sum, class by class.
A class contains strings differing by XOR combinations of the layer's masks. Each gate sends its outputs to the same class as its input.
A layer made solely of lookup gates applies their stored tables in layer order and truncates after every gate. Its constituent Majorana rotations may be noncommuting.
Other rotation layers apply their Majorana rotations. Each fermionic rotation retains its truncation schedule (see `truncate_each_mr`), and a lookup gate in a mixed layer truncates after its final rotation.
Build a layer with `GateLayer`, or use `torotationlayers` to gather consecutive commuting gates such as hoppings on disjoint bonds.
Other gate types, storage that cannot be grouped by class, and mixed or rotation layers with noncommuting constituent rotations use the gate-by-gate path. Lookup gates require numeric coefficients.
"""
function PropagationBase.applymergetruncate!(layer::GateLayer, prop_cache::AbstractMajoranaPropagationCache, thetas; truncate_each_mr=nothing, thread::Bool=true, kwargs...)
    if _islookuplayer(layer)
        truncfunc, termdrop = _truncfuncs(prop_cache; thread, kwargs...)
        lookup_plan = _lookupclassplan(layer, prop_cache, thetas, termdrop)
        if isnothing(lookup_plan)
            return PropagationBase._applygatesonebyone!(layer, prop_cache, thetas; truncate_each_mr, thread, kwargs...)
        end
        idempotent_truncation = isnothing(get(kwargs, :customtruncfunc, nothing))
        return _applylayerpass!(prop_cache, lookup_plan, truncfunc, idempotent_truncation; thread)
    end
    plan = _classplan(layer, prop_cache, thetas, truncate_each_mr)
    if isnothing(plan)
        PropagationBase._applygatesonebyone!(layer, prop_cache, thetas; truncate_each_mr, thread, kwargs...)
        return prop_cache
    end
    truncfunc, _ = _truncfuncs(prop_cache; thread, kwargs...)
    _applylayerpass!(prop_cache, plan..., truncfunc; thread)
    return prop_cache
end

_islookuplayer(layer) = !isempty(layer.gates) && all(gate -> gate isa LookupGate, layer.gates)

struct _LookupClassPlan{TT,R}
    pivots::TT
    reduction::PropagationBase._Reduction{TT}
    rules::Vector{R}
    constant_columns::Vector{Bool}
end

function _lookupclassplan(layer::GateLayer, prop_cache, thetas, termdrop)
    if !(_islookuplayer(layer) && coefftype(prop_cache) <: Number && PropagationBase._canapplylayer(prop_cache))
        return nothing
    end
    # Every lookup gate is static. The layer takes the same empty parameter vector as the gate-by-gate path.
    PropagationBase._checklayerparameters(layer, thetas)
    TT = termtype(prop_cache)
    rules = [_LookupRule(gate, TT, termdrop) for gate in layer.gates]
    masks = TT[mask for rule in rules for mask in rule.branch_masks]
    pivots, tails = PropagationBase._echelonbasis(masks)
    basis = [tails[p+1] ⊻ (one(TT) << p) for p in PropagationBase._bitpositions(pivots)]
    # A gate's syndrome is linear. Its column is constant across a class if it is zero on every basis vector.
    constant_columns = Bool[all(b -> _column(rule, b) == 1, basis) for rule in rules]
    return _LookupClassPlan(pivots, PropagationBase._Reduction(tails), rules, constant_columns)
end

@inline function PropagationBase._classrepresentative(plan::_LookupClassPlan, term)
    set_pivots = term & plan.pivots
    return term ⊻ set_pivots ⊻ PropagationBase._reduce(plan.reduction, set_pivots)
end

# The plan of a layer applied class by class, as `(plan, gate_of, truncates_each)`, or `nothing` for a layer applied gate
# by gate: every gate must be a Majorana or fermionic rotation or a lookup gate, the sum one that PropagationBase groups
# by class, with numbers as coefficients, and the Majorana rotations must commute. Rotation `k` of the plan comes from
# gate `gate_of[k]` of the layer, which truncates after each of its rotations if `truncates_each[gate_of[k]]`, and after
# its last otherwise.
function _classplan(layer::GateLayer, prop_cache, thetas, truncate_each_mr)
    if !(all(gate -> gate isa Union{MajoranaRotation,FermionicRotation,LookupGate}, layer.gates) && PropagationBase._canapplylayer(prop_cache))
        return nothing
    end

    rotations = MajoranaRotation[]
    angles = []
    gate_of = Int[]
    truncates_each = Bool[]
    function pushrotations!(gate::MajoranaRotation, theta)
        push!(truncates_each, true)
        push!(rotations, gate)
        push!(angles, theta)
        push!(gate_of, length(truncates_each))
        return
    end
    function pushrotations!(gate::FermionicRotation, theta)
        gate_rotations, coeffs, truncate_after_each_majrot = getmajoranarotations(gate, nsites(prop_cache))
        push!(truncates_each, something(truncate_each_mr, truncate_after_each_majrot))
        for (rotation, coeff) in zip(gate_rotations, coeffs)
            push!(rotations, rotation)
            # the angle that `applymergetruncate!` gives the rotation of a fermionic gate
            push!(angles, theta * coeff * 2.0)
            push!(gate_of, length(truncates_each))
        end
        return
    end
    function pushrotations!(gate::LookupGate)
        push!(truncates_each, false)
        append!(rotations, gate.rotations)
        append!(angles, gate.angles)
        append!(gate_of, fill(length(truncates_each), length(gate.rotations)))
        return
    end
    PropagationBase._foreachgate(pushrotations!, layer, thetas)

    masks = [_branchmask(rotation, prop_cache) for rotation in rotations]
    # the classes are those of commuting rotations
    for i in eachindex(masks), j in i+1:lastindex(masks)
        if !_commutes_evengate(masks[i], masks[j])
            return nothing
        end
    end
    rules = [_branchrule(rotation, prop_cache, angle) for (rotation, angle) in zip(rotations, angles)]
    plan = PropagationBase.LayerPlan(masks, rules, PropagationBase.PrecomputedLookup(masks))
    return plan, gate_of, truncates_each
end

# The two plans share the class grouping, task-local scratch and output pass.
function _applylayerpass!(prop_cache, plan, args::Vararg{Any,N}; thread::Bool) where {N}
    if length(prop_cache) == 0
        return prop_cache
    end
    TT = termtype(prop_cache)
    CT = coefftype(prop_cache)
    workspace = PropagationBase._takeworkspace(TT, CT, PropagationBase.ClassScratch{TT,CT})
    sources = PropagationBase._passsources(StorageType(prop_cache), prop_cache, workspace, thread)
    representativeof(term) = PropagationBase._classrepresentative(plan, term)
    function applytoclass!(sink, scratch, class_terms, class_coeffs)
        cache = scratch.cache
        empty!(cache)
        class_sum = mainsum(cache)
        PropagationBase._distinguishby!(class_sum, plan.pivots)
        resize!(cache, 2 * length(class_terms))
        for index in eachindex(class_terms, class_coeffs)
            add!(class_sum, class_terms[index], class_coeffs[index])
        end
        _applyclassgates!(cache, first(class_terms), plan, args...)
        for (term, coeff) in mainsum(cache)
            PropagationBase._emit!(sink, term, coeff)
        end
        return sink
    end
    PropagationBase._applytoclasses!(representativeof, applytoclass!, prop_cache, workspace, sources, thread)
    # A failed scatter may leave partial outputs in its scratch. Only completed passes return to the shared pool.
    PropagationBase._putbackworkspace!(workspace)
    return prop_cache
end

# Each acting rotation branches the class according to its rule. Its gate truncates either after each rotation or once
# all of its rotations are done. As in PropagationBase, a class that no rotation acts on is truncated as well.
function _applyclassgates!(cache, class_term, plan::PropagationBase.LayerPlan, gate_of, truncates_each, truncfunc::F) where {F}
    positions = PropagationBase._branchinggates(plan.lookup, class_term)
    # the gate whose rotations acted on the class since it was last truncated, or 0
    pending = 0
    for word in eachindex(positions)
        bits = positions[word]
        while bits != 0
            k = 64 * (word - 1) + trailing_zeros(bits) + 1
            bits &= bits - one(UInt64)
            gate = gate_of[k]
            if pending != 0 && pending != gate
                mergeandtruncate!(truncfunc, cache; thread=false)
            end
            if truncates_each[gate]
                xorbranchmergeandtruncate!(plan.rules[k], truncfunc, cache, plan.gate_masks[k]; thread=false)
                pending = 0
            else
                xorbranchmergeandtruncate!(plan.rules[k], nothing, cache, plan.gate_masks[k]; thread=false)
                pending = gate
            end
        end
    end
    if pending != 0 || all(iszero, positions)
        mergeandtruncate!(truncfunc, cache; thread=false)
    end

    return cache
end

function _applyclassgates!(cache, class_term, plan::_LookupClassPlan, truncfunc::F, idempotent_truncation::Bool) where {F}
    # Both sums are used as destinations. HashedTermSum uses full-string keys when there are more than 64 pivots.
    PropagationBase._distinguishby!(auxsum(cache), plan.pivots)
    for i in eachindex(plan.rules)
        already_truncated = idempotent_truncation && i > 1
        _applylookupinclass!(cache, plan.rules[i], class_term, plan.constant_columns[i], truncfunc, already_truncated)
    end
    return cache
end

function _applylookupinclass!(cache, rule::_LookupRule, class_term, constant_column::Bool, truncfunc::F, already_truncated::Bool) where {F}
    column = constant_column ? _column(rule, class_term) : nothing
    if column == 1
        # An identity step preserves a class which has already passed the same built-in truncations.
        already_truncated && return
    else
        # Read only the input while all paths accumulate into the destination. No output feeds back into this gate.
        output = auxsum(cache)
        for (ms, coeff) in mainsum(cache)
            source_column = isnothing(column) ? _column(rule, ms) : column
            if source_column == 1
                add!(output, ms, coeff)
                continue
            end
            add!(output, ms, coeff * rule.kept[source_column])
            _eachbranch(rule, ms, coeff, source_column) do _, new_ms, new_coeff
                add!(output, new_ms, new_coeff)
            end
        end
        empty!(mainsum(cache))
        swapsums!(cache)
    end
    mergeandtruncate!(truncfunc, mainsum(cache); thread=false)
    return
end
