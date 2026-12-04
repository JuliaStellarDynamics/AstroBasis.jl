#=
Radial basis elements from Clutton-Brock (1972), Astrophys. Space Sci. 16, 101

@WARNING: Basis adapted to razor-thin discs, not spherical systems.
To use with azimuthal elements e^{i l phi} (not spherical harmonics).

@WARNING: Index starts at n=0. We therefore define nmax = nradial-1 the maximal
radial index (as lmax for azimuthal/harmonic index l).

The "Hankel-Laguerre" functions of Clutton-Brock (1972) are written in closed form with the
Gegenbauer polynomials C_n^(l+1/2)(ρ), ρ = (x²-1)/(x²+1), x = r/rb (see the CB72Basis
docstring and the documentation for the derivation from the equations of the paper):
    U_nl(r) = -sqrt(G/rb)             c_nl            x^l / (1+x²)^(l+1/2) C_n^(l+1/2)(ρ),
    D_nl(r) = 1/(2π sqrt(G rb³))      c_nl (2n+2l+1)  x^l / (1+x²)^(l+3/2) C_n^(l+1/2)(ρ),
    c_nl    = 2^(l+1/2) sqrt(n!/(n+2l)!) (2l-1)!!.
=#

"""
    CB72Basis <: RazorThinBasis

A structure for interfacing with the radial basis elements of Clutton-Brock (1972).

# Fields
- `name::String`: Basis name (default CB72).
- `lmax::Int64`: Maximal harmonic/azimuthal index (starts at 0).
- `nradial::Int64`: Number of radial basis elements (≥ 1).
- `G::Float64`: Gravitational constant (default 1.0).
- `rb::Float64`: Radial extension (default 1.0).
- `tabPrefU::Array{Float64,2}`: Potential prefactors array, of size `(nradial, lmax+1)`.
- `tabPrefD::Array{Float64,2}`: Density prefactors array, of size `(nradial, lmax+1)`.
- `tabUl::Array{Float64,1}`: Potential elements value array.
- `tabDl::Array{Float64,1}`: Density elements value array.

# Description
The `CB72Basis` structure is the interface to the radial basis elements as defined
by Clutton-Brock (1972), a 2d match to the Plummer profile. With ``x = r/r_b`` and
``\\rho = (x^2-1)/(x^2+1)``, they are
```math
U^{\\ell}_n(r) = -\\sqrt{\\frac{G}{r_b}}\\, c^{\\ell}_n \\frac{x^\\ell}{(1+x^2)^{\\ell+1/2}} C^{\\ell+1/2}_n(\\rho), \\qquad
D^{\\ell}_n(r) = \\frac{(2n+2\\ell+1)\\, c^{\\ell}_n}{2\\pi\\sqrt{G r_b^3}} \\frac{x^\\ell}{(1+x^2)^{\\ell+3/2}} C^{\\ell+1/2}_n(\\rho),
```
with ``C^{\\lambda}_n`` the Gegenbauer polynomials and
``c^{\\ell}_n = 2^{\\ell+1/2} \\sqrt{n!/(n+2\\ell)!}\\, (2\\ell-1)!!``. They are biorthonormal,
``2\\pi \\int_0^\\infty r\\, U^{\\ell}_n D^{\\ell}_{n'} \\mathrm{d}r = -\\delta_{nn'}``, and
``U^{\\ell}_n e^{i\\ell\\phi}`` is the potential of the surface density ``D^{\\ell}_n e^{i\\ell\\phi}``.

These closed forms follow from the equations of Clutton-Brock (1972), see the
documentation: potential and density elements share the same polynomial, evaluated with
a single Gegenbauer recurrence (the recurrence (4.9) of the paper).
"""
struct CB72Basis <: RazorThinBasis

    name::String        # Basis name (default CB72)

    lmax::Int64         # Maximal harmonic/azimuthal index (starts at 0)
    nradial::Int64      # Number of radial basis elements (≥ 1)

    G::Float64          # Gravitational constant (default 1.0)
    rb::Float64         # Radial extension (default 1.0)

    tabPrefU::Array{Float64,2}  # Potential prefactors array
    tabPrefD::Array{Float64,2}  # Density prefactors array

    tabUl::Array{Float64,1}     # Potential elements value array
    tabDl::Array{Float64,1}     # Density elements value array

end


"""
    CB72Basis([name, lmax, nradial, G, rb])

Creates a CB72Basis structure (and fills the prefactors).
"""
function CB72Basis(;name::String="CB72",
                    lmax::Int64=0, nradial::Int64=1,
                    G::Float64=1., rb::Float64=1.)

    tabPrefU, tabPrefD = _CB72Prefactors(lmax, nradial, G, rb)

    return CB72Basis(name,
                     lmax, nradial,
                     G, rb,
                     tabPrefU, tabPrefD,                           # Prefactors arrays
                     zeros(Float64,nradial), zeros(Float64,nradial)) # Elements value arrays
end


##################################################
# Computation of the prefactors
##################################################
"""
    _CB72Prefactors(lmax, nradial, G, rb)

Tables `(tabPrefU, tabPrefD)`, of size `(nradial, lmax+1)`, of the prefactors
`tabPrefU[n+1,l+1] = -sqrt(G/rb) c_nl` and `tabPrefD[n+1,l+1] = (2n+2l+1) c_nl / (2π sqrt(G rb³))`,
with ``c^{\\ell}_n = 2^{\\ell+1/2} \\sqrt{n!/(n+2\\ell)!}\\, (2\\ell-1)!!``.

``c^{\\ell}_n`` is computed through the recurrence over the azimuthal number
``c^{\\ell}_n = c^{\\ell-1}_n\\, 2(2\\ell-1) / \\sqrt{(n+2\\ell)(n+2\\ell-1)}``, ``c^0_n = \\sqrt{2}``,
which avoids the overflow of the separate factorials.
"""
function _CB72Prefactors(lmax::Int64, nradial::Int64, G::Float64, rb::Float64)

    tabPrefU = zeros(Float64, nradial, lmax+1)
    tabPrefD = zeros(Float64, nradial, lmax+1)

    dimU = - sqrt(G / rb)                       # Potential basis element dimensional prefactor
    dimD = 1.0 / ( 2.0*pi*sqrt(G * (rb)^(3)) )  # Density basis element dimensional prefactor
    for n=0:nradial-1 # Loop over the radial basis numbers. ATTENTION, index starts at n=0
        c = sqrt(2.0)
        for l=0:lmax # Loop over the azimuthal numbers. ATTENTION, index starts at l=0
            (l > 0) && (c *= 2.0*(2l - 1) / sqrt((n + 2.0*l)*(n + 2.0*l - 1.0)))
            tabPrefU[n+1,l+1] = dimU * c
            tabPrefD[n+1,l+1] = dimD * c * (2n + 2l + 1)
        end
    end

    return tabPrefU, tabPrefD
end


##################################################
# Radial functions
##################################################
"""
    _ρCB72(x)

Returns the parameter -1 <= ρ <= 1 for a given dimensionless radius x = r/rb
(equation (6.2) of Clutton-Brock 1972).
"""
@inline _ρCB72(x::Float64) = (x*x - 1.0)/(x*x + 1.0)

"""
    _CB72PotentialFactor(l, x)

Radial factor ``x^\\ell / (1+x^2)^{\\ell+1/2}`` of the potential basis elements.
"""
@inline function _CB72PotentialFactor(l::Int64, x::Float64)
    q = 1.0 + x*x
    return (x/q)^l / sqrt(q)
end

"""
    _CB72DensityFactor(l, x)

Radial factor ``x^\\ell / (1+x^2)^{\\ell+3/2}`` of the density basis elements.
"""
@inline function _CB72DensityFactor(l::Int64, x::Float64)
    q = 1.0 + x*x
    return (x/q)^l / (q*sqrt(q))
end


##################################################
# AstroBasis interface
##################################################
"""
    tabUl!(basis::CB72Basis, l, r)

Fills `basis.tabUl` with the Clutton-Brock (1972) potential basis elements ``U^{\\ell}_n(r)``,
for `0 ≤ n ≤ nradial-1`.

# Warning
> l=0 is index 1, n=0 is index 1.
"""
function tabUl!(basis::CB72Basis, l::Int64, r::Float64)
    x = r / basis.rb            # Dimensionless radius
    _GegenbauerTable!(basis.tabUl, view(basis.tabPrefU, :, l+1), _CB72PotentialFactor(l, x),
                      l + 0.5, _ρCB72(x))
    return nothing
end

"""
    getUln(basis::CB72Basis, l, n, r)

Clutton-Brock (1972) potential basis element ``U^{\\ell}_n(r)``.
"""
function getUln(basis::CB72Basis, l::Int64, n::Int64, r::Float64)
    x = r / basis.rb            # Dimensionless radius
    return basis.tabPrefU[n+1,l+1] * _CB72PotentialFactor(l, x) * _Gegenbauer(l + 0.5, n, _ρCB72(x))
end

"""
    tabDl!(basis::CB72Basis, l, r)

Fills `basis.tabDl` with the Clutton-Brock (1972) density basis elements ``D^{\\ell}_n(r)``,
for `0 ≤ n ≤ nradial-1`.

# Warning
> l=0 is index 1, n=0 is index 1.
"""
function tabDl!(basis::CB72Basis, l::Int64, r::Float64)
    x = r / basis.rb            # Dimensionless radius
    _GegenbauerTable!(basis.tabDl, view(basis.tabPrefD, :, l+1), _CB72DensityFactor(l, x),
                      l + 0.5, _ρCB72(x))
    return nothing
end

"""
    getDln(basis::CB72Basis, l, n, r)

Clutton-Brock (1972) density basis element ``D^{\\ell}_n(r)``.
"""
function getDln(basis::CB72Basis, l::Int64, n::Int64, r::Float64)
    x = r / basis.rb            # Dimensionless radius
    return basis.tabPrefD[n+1,l+1] * _CB72DensityFactor(l, x) * _Gegenbauer(l + 0.5, n, _ρCB72(x))
end
