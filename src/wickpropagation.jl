# Add (direction = +1) or remove (-1) Wick contractions touching the active
# indices. Each pair is considered at its first active endpoint. Contributions
# from different pairings are summed before moving to the next endpoint.
function _wickshift!(cache, covariance, active, direction)
    processed = zero(termtype(cache))
    for a in active
        bit = one(processed) << (a - 1)
        processed |= bit
        _wickshiftindex!(cache, covariance, a, bit, processed, direction)
    end
    return cache
end

function _wickshiftindex!(cache::MajoranaPropagationCache, covariance, a, bit, processed, direction)
    sum, updates = mainsum(cache), auxsum(cache)
    _wickcontract!(updates, sum, covariance, a, bit, processed, direction)
    mergewith!(+, sum, updates)
    empty!(updates)
end

function _wickshiftindex!(cache::MultiMajoranaPropagationCache, covariance, a, bit, processed, direction)
    # Each source owns its outbox. Each destination then combines all contributions
    # to its strings before the next active index can contract those strings again.
    PropagationBase._eachzone(cache, true) do source
        _wickcontract!(outboxes(cache)[source], activesum(zonecaches(cache)[source]),
                       covariance, a, bit, processed, direction)
    end
    mergeandtruncate!(nothing, cache)
end

function _wickcontract!(updates, sum, covariance, a, bit, processed, direction)
    TT = termtype(sum)
    for (term, coeff) in sum
        iszero(term & bit) && continue
        partners = term & ~processed
        while !iszero(partners)
            b = trailing_zeros(partners) + 1
            other = one(TT) << (b - 1)
            partners ⊻= other
            i, j = minmax(a, b)
            value = covariance[i, j]
            iszero(value) && continue
            pair = bit | other
            rest = term ⊻ pair
            # M_pair M_rest = ±M_term in the package's Hermitian convention.
            sign, _ = ms_mult(pair, rest, nfermions(sum))
            push!(updates, rest, direction * real(sign) * value * coeff)
        end
    end
    return updates
end

function _wickpriority(term, coeff, covariance)
    indices = _majoranaindices(term)
    isempty(indices) && return abs2(coeff)
    block = @view covariance[indices, indices]
    norm_squared = real(det(Hermitian(I - im * block)))
    return abs2(coeff) * max(0, norm_squared)
end

function _wicktruncate!(cache, covariance, drop, max_terms; thread)
    truncate!(drop, cache; thread)
    length(cache) > max_terms && _wickbudget!(cache, covariance, max_terms)
    return
end

_wickranks(sum, covariance) = [(-_wickpriority(term, coeff, covariance), term) for (term, coeff) in sum]

function _wickbudget!(cache::MajoranaPropagationCache, covariance, max_terms)
    sum = mainsum(cache)
    ranked = _wickranks(sum, covariance)
    partialsort!(ranked, 1:max_terms)
    for k in max_terms+1:length(ranked)
        delete!(sum, ranked[k][2])
    end
end

function _wickbudget!(cache::MultiMajoranaPropagationCache, covariance, max_terms)
    # A term's global rank counts all keys up to and including it across the zones.
    # The term mask breaks ties, so exactly max_terms survive across the zones.
    parts = zonecaches(cache)
    Rank = Tuple{typeof(abs2(zero(coefftype(cache)))),termtype(cache)}
    ranks = Vector{Vector{Rank}}(undef, length(parts))
    PropagationBase._eachzone(cache, true) do z
        ranks[z] = sort!(_wickranks(activesum(parts[z]), covariance))
    end
    PropagationBase._eachzone(cache, true) do z
        ranked = ranks[z]
        lo, hi = 0, min(max_terms, length(ranked))
        while lo < hi
            mid = lo + cld(hi - lo, 2)
            global_rank = mapreduce(run -> searchsortedlast(run, ranked[mid]), +, ranks)
            if global_rank <= max_terms
                lo = mid
            else
                hi = mid - 1
            end
        end
        if lo < length(ranked)
            keep = Set(ranked[i][2] for i in 1:lo)
            filter!((mask, _) -> mask in keep, parts[z]; thread=false)
        end
    end
    PropagationBase._syncsums!(cache)
end

"""
    propagate(reference::GaussianReference, observable; max_weight=Inf, max_terms=typemax(Int), min_abs_coeff=0, thread=true, output_type=MajoranaSum)

Run the backward pass in the reference built by `gaussian_reference`. The
result contains **Wick coefficients in the input reference**. The default
`MajoranaSum` result gives the expectation as `get(storage(result), 0, 0.0)`.
A `VectorMajoranaSum` input uses vector storage during propagation. Request
`output_type=VectorMajoranaSum` to return a vector sum and read its expectation
with `PauliPropagation.getcoeff(result, 0)`.
For an odd observable the coefficient of γᵦ gives half its expected anticommutator
with γᵦ. For the ordered product with γᵦ, sum the linear coefficients cₐ
times (δₐᵦ − iΓₐᵦ) over a, using the input covariance.

`max_weight` caps Wick degree, including at initialization; zero retains only
the forward mean-field prediction. `min_abs_coeff` filters coefficient magnitude.
With a finite `max_terms`, keep the terms with largest squared coefficient
times the determinant of their submatrix of I − iΓ. Cutoffs apply after terms
have been combined in the current reference. The default keeps all nonzero
terms. Julia threads share the work within each gate. Pass `thread=false` for
serial execution.
"""
function PropagationBase.propagate(reference::GaussianReference, observable::AbstractMajoranaSum;
        max_weight::Real=Inf, max_terms::Integer=typemax(Int), min_abs_coeff::Real=0, thread::Bool=true,
        output_type::Union{Type{MajoranaSum},Type{VectorMajoranaSum}}=MajoranaSum)
    size(reference.covariance, 1) == 2 * nfermions(observable) ||
        throw(DimensionMismatch("reference and observable must have the same number of fermions"))
    max_weight >= 0 && max_terms >= 0 && min_abs_coeff >= 0 ||
        throw(ArgumentError("Gaussian propagation cutoffs must be nonnegative"))
    CT = promote_type(Float64, coefftype(observable))
    iszero(max_terms) && return output_type(CT, nsites(observable), is_spinful(observable))
    threaded = thread && Threads.nthreads() > 1
    use_vectors = observable isa VectorMajoranaSum || output_type === VectorMajoranaSum
    storage_type = use_vectors ? VectorMajoranaSum : MajoranaSum
    seed = storage_type(CT, nsites(observable), is_spinful(observable))
    zone_count = threaded ? defaultnzones() : 1
    result = (threaded || use_vectors) ? _emptyzones(seed, zone_count) : seed
    for (term, coeff) in observable
        push!(result, term, convert(CT, coeff))
    end
    cache = PropagationCache(result)
    drop = buildtruncfunc(result; max_weight, min_abs_coeff, customtruncfunc=(_, c) -> iszero(c))
    PropagationBase._withworkers(cache, threaded) do
        use_vectors && mergeandtruncate!(nothing, cache; thread=threaded)
        _wickbackward!(cache, reference, drop, max_terms; thread=threaded)
    end
    finished = extractsum!(cache)
    if finished isa MultiMajoranaSum && nzones(finished) == 1
        finished = only(zones(finished))
    end
    return finished isa output_type ? finished : output_type(finished)
end

function _wickbackward!(cache, reference, drop, max_terms; thread)
    covariance = copy(reference.covariance)
    _wickshift!(cache, covariance, axes(covariance, 1), 1)
    _wicktruncate!(cache, covariance, drop, max_terms; thread)
    for step in Iterators.reverse(reference.steps)
        length(cache) <= 1 && all(iszero, terms(cache)) && break
        quartic = length(step.indices) == 4
        # Keep the exterior Wick ordered. With contractions touching the gate
        # removed, its exact conjugation is the ordinary MP rotation kernel.
        quartic && _wickshift!(cache, covariance, step.indices, -1)
        _xorbranchstep!(step.gate, cache, step.angle, nothing, nothing; thread)
        _rotatecovariance!(covariance, step.indices, transpose(step.rotation); thread)
        quartic && _wickshift!(cache, covariance, step.indices, 1)
        _wicktruncate!(cache, covariance, drop, max_terms; thread)
    end
    return cache
end
