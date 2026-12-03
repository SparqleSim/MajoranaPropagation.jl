# Propagation

## Propagate

```@autodocs
Modules = [MajoranaPropagation]
Pages = ["src/propagation.jl"]
```

## Two-pass propagation from a Gaussian input

Build the reference once for a circuit, then reuse it for each observable:

```julia
circuit, angles = hubbard_circ_fermionic_sites_single_layer([(1, 2)], 2, 1.0, 2.0, 0.1)
reference = gaussian_reference(circuit, angles, FockState(2, [1], [2]))
density = MajoranaSum(2, :nup, 1)
result = propagate(reference, density; max_weight=4, max_terms=1000)
expectation = get(storage(result), 0, 0.0)
```

The returned coefficients multiply strings centered on the input state. Read the
identity coefficient directly for the expectation. A real covariance matrix can
replace the Fock state for a general Gaussian input.

```@autodocs
Modules = [MajoranaPropagation]
Pages = ["src/gaussianreference.jl", "src/wickpropagation.jl"]
Private = false
```

## Propagation Cache

```@autodocs
Modules = [MajoranaPropagation]
Pages = ["src/propagationcache.jl"]
```
