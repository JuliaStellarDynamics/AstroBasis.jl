"""
Radial basis elements from Hernquist & Ostriker (1992)

Member α = 1 of the Zhao (1996) family: see src/Zhao.jl for the implementation.
"""

# set the data path for the (optional) pre-computed basis prefactors
data_path_hernquist() = abspath(joinpath(@__DIR__, "tables", "data_HO92_lmax_50_nmax_200.h5"))


"""
    HernquistBasis <: AbstractZhaoBasis

A structure for interfacing with the radial basis elements from Hernquist & Ostriker (1992).

# Fields
- `name::String`: Basis name (default Hernquist).
- `lmax::Int64`: Maximal harmonic index (starts at 0).
- `nradial::Int64`: Number of radial basis elements (≥ 1).
- `G::Float64`: Gravitational constant (default 1.0).
- `rb::Float64`: Radial extension (default 1.0).
- `tabPrefU::Array{Float64,2}`: Potential prefactors array.
- `tabPrefD::Array{Float64,2}`: Density prefactors array.
- `tabUl::Array{Float64,1}`: Potential elements value array.
- `tabDl::Array{Float64,1}`: Density elements value array.

# Description
The `HernquistBasis` structure is used to access the radial basis elements as defined
by Hernquist & Ostriker (1992), a match to the Hernquist (1990) profile. With ``x = r/r_b``,
```math
U^{\\ell}_n(r) \\propto \\frac{x^\\ell}{(1+x)^{2\\ell+1}} C^{2\\ell+3/2}_n\\left(\\frac{x-1}{x+1}\\right), \\qquad
D^{\\ell}_n(r) \\propto \\frac{x^{\\ell-1}}{(1+x)^{2\\ell+3}} C^{2\\ell+3/2}_n\\left(\\frac{x-1}{x+1}\\right).
```
It is the member α = 1 of the Zhao (1996) family, equivalent to
`ZhaoBasis(alpha=1.0)` (see [`ZhaoBasis`](@ref)).
"""
struct HernquistBasis <: AbstractZhaoBasis

    name::String        # Basis name (default Hernquist)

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
    HernquistBasis([name, lmax, nradial, G, rb, filename])

Create a HernquistBasis structure and fill prefactors.

# Arguments
- `name::String="Hernquist"`: Basis name.
- `lmax::Int64=0`: Maximal harmonic index (starts at 0).
- `nradial::Int64=1`: Number of radial basis elements (≥ 1).
- `G::Float64=1.0`: Gravitational constant.
- `rb::Float64=1.0`: Radial extension.
- `filename::String=""`: If empty, the prefactors are computed analytically. Otherwise, path
  to a file of pre-computed prefactors (e.g. `AstroBasis.data_path_hernquist()`, limited to
  `lmax ≤ 50` and `nradial ≤ 200`).

# Example
```julia
# Creating a HernquistBasis with default parameters
hernquist_basis = HernquistBasis()

# Creating a HernquistBasis with custom parameters
custom_basis = HernquistBasis(name="CustomBasis", lmax=10, nradial=5, G=2.0, rb=2.0)
```
"""
function HernquistBasis(;name::String="Hernquist",
                         lmax::Int64=0, nradial::Int64=1,
                         G::Float64=1., rb::Float64=1.,
                         filename::String="")

    tabPrefU, tabPrefD = _ZhaoPrefactors(1.0, lmax, nradial, G, rb, filename)

    return HernquistBasis(name,
                          lmax, nradial,
                          G, rb,
                          tabPrefU, tabPrefD,                           # Prefactors arrays
                          zeros(Float64,nradial), zeros(Float64,nradial)) # Elements value arrays
end

zhaoalpha(::HernquistBasis) = 1.0

# Gegenbauer polynomials (backward compatibility)
_ClnHernquist(λ::Float64, n::Int64, ξ::Float64) = _Gegenbauer(λ, n, ξ)
