struct _ReferenceStep{TT<:Integer}
    gate::MajoranaRotation{TT}
    angle::Float64
    indices::Vector{Int}
    rotation::Matrix{Float64}
end

"""
    GaussianReference

A forward mean-field trajectory for use with `propagate`. The input and final
covariances are `initial_covariance` and `covariance`. Intermediate covariances
are recovered by undoing the stored two- or four-Majorana rotations.
"""
struct GaussianReference{TT<:Integer}
    initial_covariance::Matrix{Float64}
    covariance::Matrix{Float64}
    steps::Vector{_ReferenceStep{TT}}
end

function _initialcovariance(state::FockState)
    n = state.is_spinful ? 2 * state.n_sites : state.n_sites
    covariance = zeros(2n, 2n)
    for j in 1:n
        value = _fock_has_fermion(state.occupied_sites, j) ? 1.0 : -1.0
        covariance[2j - 1, 2j] = value
        covariance[2j, 2j - 1] = -value
    end
    return covariance
end

function _initialcovariance(input::AbstractMatrix{<:Real})
    n, m = size(input)
    n == m && iseven(n) || throw(DimensionMismatch("a Majorana covariance must be square and even-dimensional"))
    covariance = Matrix{Float64}(input)
    all(isfinite, covariance) && isapprox(covariance, -transpose(covariance)) ||
        throw(ArgumentError("the covariance must be finite and antisymmetric"))
    covariance = (covariance - transpose(covariance)) / 2
    isempty(covariance) || opnorm(covariance) <= 1 + sqrt(eps(Float64)) ||
        throw(ArgumentError("the covariance must have singular values at most one"))
    return covariance
end

"""
    gaussian_reference(circuit, thetas, input)

Build the forward Gaussian reference in circuit order from a `FockState` or a
real covariance matrix `Γ[a,b] = i⟨γₐγᵦ⟩` for `a ≠ b`. Both pure and mixed
Gaussian inputs are supported. Gates and their angles use the same convention
as ordinary propagation. Each quadratic rotation is exact; each quartic
rotation updates the covariance using the current two-point averages.
"""
function gaussian_reference(circuit, thetas, input::Union{FockState,AbstractMatrix{<:Real}})
    initial = _initialcovariance(input)
    TT = getinttype(size(initial, 1) ÷ 2)
    reference = GaussianReference(initial, copy(initial), _ReferenceStep{TT}[])
    return PropagationBase._propagate!(_forwardgate!, circuit, reference, thetas)
end

function _rotatecovariance!(covariance, indices, rotation)
    @views covariance[indices, :] .= rotation * covariance[indices, :]
    @views covariance[:, indices] .= covariance[:, indices] * transpose(rotation)
    return covariance
end

function _forwardgate!(gate::MajoranaRotation, reference::GaussianReference{TT}, theta::Real) where {TT<:Integer}
    indices = _majoranaindices(gate.ms_int)
    isempty(indices) && return  # a multiple of the identity supplies only a phase
    last(indices) <= size(reference.covariance, 1) || throw(ArgumentError("gate acts outside the covariance matrix"))
    angle = Float64(theta)
    isfinite(angle) || throw(ArgumentError("a Gaussian reference requires finite rotation angles"))
    if length(indices) == 2
        s, c = sincos(angle)
        rotation = [c s; -s c]
    elseif length(indices) == 4
        a, b, c, d = indices
        Γ = reference.covariance
        # In this package M_abcd = +γₐγᵦγ𝒸γ𝒹, so the bilinear ab carries -Γ[c,d].
        upper = [0 -Γ[c,d] Γ[b,d] -Γ[b,c];
                 0       0 -Γ[a,d] Γ[a,c];
                 0       0       0 -Γ[a,b];
                 0       0       0       0]
        rotation = exp(angle * (upper - transpose(upper)))
    else
        throw(ArgumentError("Gaussian-reference propagation requires quadratic or quartic Majorana rotations"))
    end
    _rotatecovariance!(reference.covariance, indices, rotation)
    push!(reference.steps, _ReferenceStep(MajoranaRotation(TT(gate.ms_int)), angle, indices, rotation))
    return
end

function _forwardgate!(gate::FermionicRotation, reference::GaussianReference, theta)
    all(>(0), gate.sites) || throw(ArgumentError("fermionic sites must be positive"))
    rotations, coefficients, _ = getmajoranarotations(gate, maximum(gate.sites))
    # The native FermionicRotation applies its expansion in this order in the backward pass.
    for k in reverse(eachindex(rotations))
        _forwardgate!(rotations[k], reference, 2 * coefficients[k] * theta)
    end
    return
end

function _forwardgate!(layer::GateLayer, reference::GaussianReference, params=())
    PropagationBase._foreachgate(layer, params) do gate, args...
        _forwardgate!(gate, reference, args...)
    end
    return
end

_forwardgate!(gate::FrozenGate, reference::GaussianReference) = _forwardgate!(gate.gate, reference, gate.parameter)
_forwardgate!(gate, ::GaussianReference, args...) = throw(ArgumentError("unsupported Gaussian-reference gate $(typeof(gate))"))
