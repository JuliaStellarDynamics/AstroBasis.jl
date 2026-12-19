# Common interface

All the bases are organised around the same structure fields and functions, so that one can switch between bases seamlessly.

## Basis structure

A basis is a structure, subtype of `AstroBasis.SphericalBasis` (3d) or `AstroBasis.RazorThinBasis` (2d), with (at least) the fields
- `name`: basis name;
- `lmax`: maximal harmonic (or azimuthal) number, ``0 \leq \ell \leq`` `lmax`;
- `nradial`: number of radial elements, ``0 \leq n \leq`` `nradial-1`;
- `G`: gravitational constant;
- `rb`: basis scale radius;
- `tabUl`, `tabDl`: arrays of length `nradial`, filled by [`tabUl!`](@ref) and [`tabDl!`](@ref).

The harmonic and radial numbers start at 0: the element ``n`` is stored at index `n+1` of `tabUl` and `tabDl`.

To define your own basis, define such a structure and the methods of [`getUln`](@ref), [`getDln`](@ref), [`tabUl!`](@ref) and [`tabDl!`](@ref) for it (see the example notebook [`examples/test_AstroBasis.ipynb`](https://github.com/JuliaStellarDynamics/AstroBasis.jl/blob/main/examples/test_AstroBasis.ipynb)).

```@docs
AstroBasis.dimension
AstroBasis.getparameters
```

## Potential elements

```@docs
AstroBasis.getUln
AstroBasis.tabUl!
```

## Density elements

```@docs
AstroBasis.getDln
AstroBasis.tabDl!
```
