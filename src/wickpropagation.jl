# Add (direction = +1) or remove (-1) Wick contractions touching the active
# indices. Each pair is considered at its first active endpoint. Contributions
# from different pairings are summed before moving to the next endpoint.
function _wickshift!(cache::MajoranaPropagationCache, covariance, active, direction)
    sum, updates = mainsum(cache), auxsum(cache)
    TT = termtype(sum)
    processed = zero(TT)
    for a in active
        bit = one(TT) << (a - 1)
        processed |= bit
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
                add!(updates, rest, direction * real(sign) * value * coeff)
            end
        end
        mergewith!(+, sum, updates)
        empty!(updates)
    end
    return cache
end

function _wickpriority(term, coeff, covariance)
    indices = _majoranaindices(term)
    isempty(indices) && return abs2(coeff)
    block = @view covariance[indices, indices]
    norm_squared = real(det(Hermitian(I - im * block)))
    return abs2(coeff) * max(0, norm_squared)
end

function _wicktruncate!(sum, covariance, drop, max_terms)
    truncate!(drop, sum)
    if length(sum) > max_terms
        # Evaluate each determinant once. The mask breaks ties reproducibly.
        ranked = [(-_wickpriority(term, coeff, covariance), term) for (term, coeff) in sum]
        partialsort!(ranked, 1:max_terms)
        for k in max_terms+1:length(ranked)
            delete!(sum, ranked[k][2])
        end
    end
    return sum
end

"""
    propagate(reference::GaussianReference, observable; max_weight=Inf, max_terms=typemax(Int), min_abs_coeff=0)

Run the backward pass in the reference built by `gaussian_reference`. Return a
dictionary-backed `MajoranaSum` of **Wick coefficients in the input reference**.
The expectation in that Gaussian input is `get(storage(result), 0, 0.0)`.
For an odd observable the coefficient of γᵦ gives half its expected anticommutator
with γᵦ. For the ordered product with γᵦ, sum the linear coefficients cₐ
times (δₐᵦ − iΓₐᵦ) over a, using the input covariance.

`max_weight` caps Wick degree, including at initialization; zero retains only
the forward mean-field prediction. `min_abs_coeff` filters coefficient magnitude.
With a finite `max_terms`, keep the terms with largest squared coefficient
times the determinant of their submatrix of I − iΓ. Cutoffs apply after terms
have been combined in the current reference. The default keeps all nonzero terms.
"""
function PropagationBase.propagate(reference::GaussianReference, observable::AbstractMajoranaSum;
        max_weight::Real=Inf, max_terms::Integer=typemax(Int), min_abs_coeff::Real=0)
    size(reference.covariance, 1) == 2 * nfermions(observable) ||
        throw(DimensionMismatch("reference and observable must have the same number of fermions"))
    max_weight >= 0 && max_terms >= 0 && min_abs_coeff >= 0 ||
        throw(ArgumentError("Gaussian propagation cutoffs must be nonnegative"))
    CT = promote_type(Float64, coefftype(observable))
    result = MajoranaSum(CT, nsites(observable), is_spinful(observable))
    for (term, coeff) in observable
        add!(result, term, convert(CT, coeff))
    end

    covariance = copy(reference.covariance)
    cache = MajoranaPropagationCache(result)
    _wickshift!(cache, covariance, axes(covariance, 1), 1)
    drop = buildtruncfunc(result; max_weight, min_abs_coeff, customtruncfunc=(_, c) -> iszero(c))
    _wicktruncate!(result, covariance, drop, max_terms)
    for step in Iterators.reverse(reference.steps)
        all(iszero, terms(mainsum(cache))) && break
        quartic = length(step.indices) == 4
        # Keep the exterior Wick ordered. With contractions touching the gate
        # removed, its exact conjugation is the ordinary MP rotation kernel.
        quartic && _wickshift!(cache, covariance, step.indices, -1)
        _xorbranchstep!(step.gate, cache, step.angle, nothing, nothing; thread=false)
        _rotatecovariance!(covariance, step.indices, transpose(step.rotation))
        quartic && _wickshift!(cache, covariance, step.indices, 1)
        _wicktruncate!(mainsum(cache), covariance, drop, max_terms)
    end
    return mainsum(cache)
end
