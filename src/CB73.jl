"""
Radial basis elements from Clutton-Brock (1973)

Member α = 1/2 of the Zhao (1996) family: see src/Zhao.jl for the implementation.
"""

# set the data path for the (optional) pre-computed basis prefactors
data_path_cb73() = abspath(joinpath(@__DIR__, "tables", "data_CB73_lmax_50_nmax_200.h5"))


"""
    CB73Basis <: AbstractZhaoBasis

A structure for accessing the radial basis elements of Clutton-Brock (1973).

# Fields
- `name::String`: Basis name (default CB73).
- `lmax::Int64`: Maximal harmonic index (starts at 0).
- `nradial::Int64`: Number of radial basis elements (≥ 1).
- `G::Float64`: Gravitational constant (default 1.0).
- `rb::Float64`: Radial extension (default 1.0).
- `tabPrefU::Array{Float64,2}`: Potential prefactors array.
- `tabPrefD::Array{Float64,2}`: Density prefactors array.
- `tabUl::Array{Float64,1}`: Potential elements value array.
- `tabDl::Array{Float64,1}`: Density elements value array.

# Description
The `CB73Basis` structure is used to access the radial basis elements as defined
by Clutton-Brock (1973), a match to the Plummer (1911) profile. With ``x = r/r_b``,
```math
U^{\\ell}_n(r) \\propto \\frac{x^\\ell}{(1+x^2)^{\\ell+1/2}} C^{\\ell+1}_n\\left(\\frac{x^2-1}{x^2+1}\\right), \\qquad
D^{\\ell}_n(r) \\propto \\frac{x^\\ell}{(1+x^2)^{\\ell+5/2}} C^{\\ell+1}_n\\left(\\frac{x^2-1}{x^2+1}\\right).
```
It is the member α = 1/2 of the Zhao (1996) family, equivalent to
`ZhaoBasis(alpha=0.5)` (see [`ZhaoBasis`](@ref)).
"""
struct CB73Basis <: AbstractZhaoBasis

    name::String        # Basis name (default CB73)

    lmax::Int64         # Maximal harmonic index (starts at 0)
    nradial::Int64      # Number of radial basis elements (≥ 1)

    G::Float64          # Gravitational constant (default 1.0)
    rb::Float64         # Radial extension (default 1.0)

    tabPrefU::Array{Float64,2}  # Potential prefactors array
    tabPrefD::Array{Float64,2}  # Density prefactors array

    tabUl::Array{Float64,1}     # Potential elements value array
    tabDl::Array{Float64,1}     # Density elements value array

end


"""
    CB73Basis([name, lmax, nradial, G, rb, filename])

Create a CB73Basis structure and fill prefactors.

# Arguments
- `name::String="CB73"`: Basis name.
- `lmax::Int64=0`: Maximal harmonic index (starts at 0).
- `nradial::Int64=1`: Number of radial basis elements (≥ 1).
- `G::Float64=1.0`: Gravitational constant.
- `rb::Float64=1.0`: Radial extension.
- `filename::String=""`: If empty, the prefactors are computed analytically. Otherwise, path
  to a file of pre-computed prefactors (e.g. `AstroBasis.data_path_cb73()`, limited to
  `lmax ≤ 50` and `nradial ≤ 200`).

# Example
```julia
# Creating a CB73Basis with default parameters
cb73_basis = CB73Basis()

# Creating a CB73Basis with custom parameters
custom_basis = CB73Basis(name="CustomBasis", lmax=10, nradial=5, G=2.0, rb=2.0)
```
"""
function CB73Basis(;name::String="CB73",
                    lmax::Int64=0, nradial::Int64=1,
                    G::Float64=1., rb::Float64=1.,
                    filename::String="")

    tabPrefU, tabPrefD = _ZhaoPrefactors(0.5, lmax, nradial, G, rb, filename)

    return CB73Basis(name,
                     lmax, nradial,
                     G, rb,
                     tabPrefU, tabPrefD,                           # Prefactors arrays
                     zeros(Float64,nradial), zeros(Float64,nradial)) # Elements value arrays
end

zhaoalpha(::CB73Basis) = 0.5

# Gegenbauer polynomials (backward compatibility)
_ClnCB73(λ::Float64, n::Int64, ξ::Float64) = _Gegenbauer(λ, n, ξ)
