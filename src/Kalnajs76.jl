"""
Radial basis elements from Kalnajs (1976)

@WARNING: Basis adapted to razor-thin discs, not spherical systems.
To use with azimuthal elements e^{i l phi} (not spherical harmonics).

@WARNING: Index starts at n=0. We therefore define nmax = nradial-1 the maximal
radial index (as lmax for azimuthal/harmonic index l).

Numerical method:

  * The polynomials are hypergeometric sums of monomials x^(2i+2j) whose
    coefficients alternate in sign and grow like 10^(0.77 n): evaluating these
    sums in Float64 is dominated by round-off for n ≳ 20. Instead, the exact
    monomial coefficients are computed once in BigFloat, the polynomials are
    re-expanded on Chebyshev polynomials T_j(2x²-1) (exact, since they are
    polynomials in x²), and they are evaluated in Float64 with the Clenshaw
    recurrence, which is backward stable (the Chebyshev coefficients of a
    bounded polynomial are bounded).

  * The density vanishes for R > rb but the potential does not. With
    `exterior=1` (default) the exterior potential is computed from the in-plane
    multipole expansion of 1/|r - r'| (Laplace coefficients):
        U_ln(r > rb) = -2πG (1/2)_l/l! Σ_m c_m r^-(l+1+2m) ∫_0^rb D_ln(r') r'^(l+2m+1) dr',
        c_m = (1/2)_m (l+1/2)_m / ((l+1)_m m!).
    With `exterior=0` the potential is set to zero for R > rb.
"""

using LinearAlgebra

"""
    K76Basis <: RazorThinBasis

A structure for interfacing with the radial basis elements of Kalnajs (1976).

# Fields
- `name::String`: Basis name (default K76).
- `lmax::Int64`: Maximal harmonic/azimuthal index (starts at 0).
- `nradial::Int64`: Number of radial basis elements (≥ 1).
- `G::Float64`: Gravitational constant (default 1.0).
- `rb::Float64`: Radial extension, i.e. the Kalnajs radius beyond which the density vanishes (default 1.0).
- `kKA::Int64`: Basis index specific to Kalnajs (1976) (≥ 1, default 1).
- `exterior::Int64`: `1` to compute the potential for `r > rb` (default), `0` to set it to zero there.
- `nmoments::Int64`: Number of terms kept in the exterior multipole series.
- `cU::Array{Float64,3}`: Chebyshev coefficients of the interior potential polynomials, of size `(nradial, nradial+kKA, lmax+1)`.
- `cD::Array{Float64,3}`: Chebyshev coefficients of the density polynomials (times ``(1-x^2)^{k-1}``), of size `(nradial, nradial+kKA-1, lmax+1)`.
- `cE::Array{Float64,3}`: Exterior multipole series coefficients, of size `(nradial, nmoments, lmax+1)` (`(nradial, 1, lmax+1)` if `exterior=0`).
- `tabUl::Array{Float64,1}`: Potential elements value array.
- `tabDl::Array{Float64,1}`: Density elements value array.
- `wb1::Array{Float64,1}`, `wb2::Array{Float64,1}`: Clenshaw recurrence workspaces.

# Description
The `K76Basis` structure gives access to the radial basis elements as defined by
Kalnajs (1976), normalised such that
```math
2\\pi \\int_0^{r_b} R\\, U^{\\ell}_n(R)\\, D^{\\ell}_{n'}(R)\\, \\mathrm{d}R = -\\delta_{nn'},
```
where, with ``x = R/r_b`` and ``k`` = `kKA`,
```math
D^{\\ell}_n(R) \\propto x^\\ell\\,(1-x^2)^{k-1/2}\\,Q^{k\\ell}_n(1-x^2), \\qquad
U^{\\ell}_n(R) \\propto x^\\ell\\,P^{k\\ell}_n(x^2) \\quad (R \\leq r_b),
```
``P`` and ``Q`` being polynomials of degree ``n+k`` and ``n``.

The monomial expansions of these polynomials alternate in sign, with coefficients
growing like ``10^{0.77n}``: evaluated in `Float64`, they lose all accuracy for
``n \\gtrsim 20``. `K76Basis` instead computes the exact monomial
coefficients once in `BigFloat`, re-expands the polynomials on Chebyshev polynomials
``T_j(2x^2-1)`` and evaluates them in `Float64` with the (backward stable) Clenshaw
recurrence. The basis elements are then accurate to ``\\sim 10^{-13}`` for any ``n``
(tested up to `nradial = 72` and `kKA = 7`).

The potential is not truncated beyond ``r_b`` (unless `exterior=0`):
for ``R > r_b`` it is computed from the multipole expansion of the (vanishing beyond
``r_b``) density,
```math
U^{\\ell}_n(R) = -2\\pi G \\frac{(1/2)_\\ell}{\\ell!} \\sum_{m\\geq 0} c_m\\, R^{-(\\ell+1+2m)} \\int_0^{r_b} D^{\\ell}_n(R')\\, R'^{\\,\\ell+2m+1}\\, \\mathrm{d}R',
\\qquad c_m = \\frac{(1/2)_m\\, (\\ell+1/2)_m}{(\\ell+1)_m\\, m!}.
```
The series is truncated at `nmoments` terms. The truncation error is largest for
``R \\to r_b^+``, where it scales like ``\\mathrm{nmoments}^{-(k+1/2)}``: with the default
`nmoments = 20000` it is ``\\approx 3 \\times 10^{-5}`` of ``\\max|U|`` for `kKA = 1`,
``\\approx 4 \\times 10^{-8}`` for `kKA = 2` and ``\\lesssim 10^{-13}`` for `kKA ≥ 4`. It then decreases
like ``(r_b/R)^{2\\,\\mathrm{nmoments}}``, i.e. it is negligible for ``R \\gtrsim (1 + 10/\\mathrm{nmoments})\\, r_b``.
Only the terms needed for ``(r_b/R)^{2m} > 10^{-16}`` are summed: the exterior evaluation is as
fast as the interior one far from ``r_b``, and slower (up to `nmoments` terms) for ``R \\to r_b^+``.

`tabUl!`/`tabDl!` use workspaces stored in the structure: as for the other bases, use one
copy of the basis per thread (e.g. `deepcopy`).

# Example
```julia
using AstroBasis

basis = K76Basis(lmax=2, nradial=48, rb=15.0, kKA=1)

tabUl!(basis, 2, 3.0)      # fills basis.tabUl with U_{l=2,n}(r=3) for n = 0..nradial-1
getDln(basis, 2, 47, 3.0)  # density element l=2, n=47 at r=3
```
"""
struct K76Basis <: RazorThinBasis

    name::String        # Basis name (default K76)

    lmax::Int64         # Maximal harmonic/azimuthal index (starts at 0)
    nradial::Int64      # Number of radial basis elements (≥ 1)

    G::Float64          # Gravitational constant (default 1.0)
    rb::Float64         # Radial extension (default 1.0)

    kKA::Int64          # Basis index (≥ 1)

    exterior::Int64     # 1: exact exterior potential, 0: U = 0 for r > rb
    nmoments::Int64     # Number of terms of the exterior multipole series

    cU::Array{Float64,3}        # (nradial, nradial+kKA, lmax+1) Chebyshev coefficients of the interior potential polynomials
    cD::Array{Float64,3}        # (nradial, nradial+kKA-1, lmax+1) Chebyshev coefficients of (1-x²)^(k-1) × density polynomials
    cE::Array{Float64,3}        # (nradial, nmoments, lmax+1) exterior series coefficients

    tabUl::Array{Float64,1}     # Potential elements value array
    tabDl::Array{Float64,1}     # Density elements value array

    wb1::Array{Float64,1}       # Clenshaw workspaces
    wb2::Array{Float64,1}
end


"""
    K76Basis([name, lmax, nradial, G, rb, kKA, exterior, nmoments, nquad, precision])

Creates a `K76Basis` structure, i.e. computes the Chebyshev coefficients of the
basis elements for `0 ≤ l ≤ lmax` and `0 ≤ n ≤ nradial-1`.

# Keyword arguments
- `name::String="K76"`: basis name.
- `lmax::Int64=0`: maximal harmonic/azimuthal index.
- `nradial::Int64=1`: number of radial basis elements.
- `G::Float64=1.`: gravitational constant.
- `rb::Float64=1.`: radial extension of the basis.
- `kKA::Int64=1`: Kalnajs (1976) basis index (≥ 1).
- `exterior::Integer=1`: `1` to compute the potential beyond `rb`, `0` to set it to zero.
- `nmoments::Int64=20000`: number of terms kept in the exterior multipole series.
- `nquad::Int64=2000`: number of Gauss-Legendre nodes used to compute the exterior series coefficients.
- `precision::Int64=1024`: `BigFloat` precision (in bits) used to compute the exact polynomial
  coefficients. The default is enough up to `nradial ≈ 300`; a warning is issued if it is too low.

Construction cost is dominated by the exterior series coefficients
(``\\propto`` `(lmax+1) × nradial × nmoments × nquad`, about one second per azimuthal number
for `nradial = 48`). Use `exterior=0` if the potential beyond `rb` is not needed.
"""
function K76Basis(;name::String="K76",
                   lmax::Int64=0, nradial::Int64=1,
                   G::Float64=1., rb::Float64=1., kKA::Int64=1,
                   exterior::Integer=1, nmoments::Int64=20000,
                   nquad::Int64=2000, precision::Int64=1024)

    (lmax ≥ 0)                || throw(ArgumentError("lmax must be ≥ 0 (got $lmax)."))
    (nradial ≥ 1)             || throw(ArgumentError("nradial must be ≥ 1 (got $nradial)."))
    (kKA ≥ 1)                 || throw(ArgumentError("Kalnajs index kKA must be ≥ 1 (got $kKA)."))
    (exterior in (0, 1))      || throw(ArgumentError("exterior must be 0 or 1 (got $exterior)."))
    (nmoments ≥ 1)            || throw(ArgumentError("nmoments must be ≥ 1 (got $nmoments)."))
    (nquad ≥ 1)               || throw(ArgumentError("nquad must be ≥ 1 (got $nquad)."))
    (G > 0.0 && rb > 0.0)     || throw(ArgumentError("G and rb must be positive (got G=$G, rb=$rb)."))

    cU, cD = _ChebyshevCoefficientsK76(lmax, nradial, kKA, precision)
    cE = (exterior == 1) ? _ExteriorCoefficientsK76(cD, lmax, nradial, nmoments, nquad) :
                           zeros(Float64, nradial, 1, lmax+1)

    return K76Basis(name,
                    lmax, nradial,
                    G, rb, kKA,
                    Int64(exterior), nmoments,
                    cU, cD, cE,
                    zeros(Float64, nradial), zeros(Float64, nradial), # Elements value arrays
                    zeros(Float64, nradial), zeros(Float64, nradial)) # Clenshaw workspaces
end


##################################################
# Exact (BigFloat) polynomial coefficients
##################################################
"""
    _PochhammerK76(a::BigFloat, i)

Pochhammer symbol (rising factorial) ``(a)_i = a (a+1) \\dots (a+i-1)``, in `BigFloat`.
"""
function _PochhammerK76(a::BigFloat, i::Integer)
    res = one(BigFloat)
    for q = 0:i-1
        res *= a + q
    end
    return res
end

"""
    _ΓK76(twice)

``\\Gamma(\\mathrm{twice}/2)`` for integer or half-integer arguments, in `BigFloat`.
"""
function _ΓK76(twice::Integer)
    if iseven(twice)
        return BigFloat(factorial(big(twice ÷ 2 - 1)))
    else
        m = (twice - 1) ÷ 2                     # Γ(m + 1/2) = (2m)! √π / (4^m m!)
        return BigFloat(factorial(big(2m))) / (big(4)^m * factorial(big(m))) * sqrt(BigFloat(π))
    end
end

"""
    _PcoeffK76(k, l, n)

Dimensionless potential prefactor of Kalnajs (1976), in `BigFloat` (see `PcoeffK76`).
"""
_PcoeffK76(k, l, n) = sqrt((2k + l + 2n + big(1) / 2) * _ΓK76(4k + 2l + 2n + 1) * _ΓK76(2l + 2n + 1) /
                            (_ΓK76(4k + 2n + 2) * _ΓK76(2l + 2)^2 * _ΓK76(2n + 2)))

"""
    _ScoeffK76(k, l, n)

Dimensionless density prefactor of Kalnajs (1976), in `BigFloat` (see `ScoeffK76`).
"""
_ScoeffK76(k, l, n) = _ΓK76(2k + 2) / (BigFloat(π) * _ΓK76(4k + 2) * _ΓK76(2k + 1)) *
                       sqrt((2k + l + 2n + big(1) / 2) * _ΓK76(4k + 2n + 2) * _ΓK76(4k + 2l + 2n + 1) /
                            (_ΓK76(2l + 2n + 1) * _ΓK76(2n + 2)))

"""
    _PotentialMonomialsK76(k, l, n)

Monomial coefficients `a[j+1]` (in ``s = x^2``, `0 ≤ j ≤ n+k`) of the dimensionless interior
potential polynomial, including its prefactor: ``U^\\ell_n = -\\sqrt{G/r_b}\\, x^\\ell \\sum_j a_{j+1} s^j``.
"""
function _PotentialMonomialsK76(k, l, n)
    h = big(1) / 2
    a = zeros(BigFloat, n + k + 1)
    for i = 0:k, j = 0:n
        a[i+j+1] += _PochhammerK76(BigFloat(-k), i) * _PochhammerK76(l + h, i) *
                    _PochhammerK76(2k + l + n + h, j) * _PochhammerK76(i + l + h, j) * _PochhammerK76(BigFloat(-n), j) /
                    (_PochhammerK76(BigFloat(l + 1), i) * _PochhammerK76(big(1.0), i) *
                     _PochhammerK76(BigFloat(l + i + 1), j) * _PochhammerK76(l + h, j) * _PochhammerK76(big(1.0), j))
    end
    return _PcoeffK76(k, l, n) .* a
end

"""
    _DensityMonomialsK76(k, l, n)

Monomial coefficients `b[j+1]` (in ``y = 1 - x^2``, `0 ≤ j ≤ n`) of the dimensionless density
polynomial, including its prefactor: ``D^\\ell_n = x^\\ell (1-x^2)^{k-1/2} \\sum_j b_{j+1} y^j / \\sqrt{G r_b^3}``.
"""
function _DensityMonomialsK76(k, l, n)
    h = big(1) / 2
    b = [_PochhammerK76(2k + l + n + h, j) * _PochhammerK76(BigFloat(k + 1), j) * _PochhammerK76(BigFloat(-n), j) /
         (_PochhammerK76(BigFloat(2k + 1), j) * _PochhammerK76(k + h, j) * _PochhammerK76(big(1.0), j)) for j = 0:n]
    return (-1)^n * _ScoeffK76(k, l, n) .* b
end

"""
    _HornerK76(c, z)

Evaluates the polynomial ``\\sum_q c_q z^{q-1}`` (in `BigFloat`).
"""
function _HornerK76(c::Vector{BigFloat}, z::BigFloat)
    res = zero(BigFloat)
    for q = length(c):-1:1
        res = res * z + c[q]
    end
    return res
end

"""
    _ChebyshevNodesK76(N)

Chebyshev-Gauss nodes ``y_i`` and matrix ``T_{ij} = T_{j-1}(y_i)`` (in `BigFloat`), for the
exact interpolation of polynomials of degree ≤ `N-1`.
"""
function _ChebyshevNodesK76(N::Int)
    θ = [BigFloat(π) * (i + big(1) / 2) / N for i = 0:N-1]
    return cos.(θ), [cos(j * θ[i]) for i = 1:N, j = 0:N-1]
end

"""
    _ChebyshevInterpolationK76(fv, T)

Chebyshev coefficients on ``y \\in [-1,1]`` of a polynomial of degree ≤ `N-1`, given its values
`fv` at the `N` Chebyshev-Gauss nodes (see `_ChebyshevNodesK76`).
"""
function _ChebyshevInterpolationK76(fv::Vector{BigFloat}, T::Matrix{BigFloat})
    N = length(fv)
    c = (2 / BigFloat(N)) .* (transpose(T) * fv)
    c[1] /= 2
    return c
end

"""
    _ChebyshevCoefficientsK76(lmax, nradial, k, precision)

Chebyshev coefficients (in ``y = 2x^2-1``) of the potential and density polynomials, computed
exactly in `BigFloat` (with `precision` bits) and rounded to `Float64`.

Returns `(cU, cD)`, with
- `cU[n+1, :, l+1]` the coefficients of the interior potential polynomial (degree ``n+k`` in ``x^2``),
- `cD[n+1, :, l+1]` the coefficients of ``(1-x^2)^{k-1}`` × the density polynomial (degree
  ``n+k-1`` in ``x^2``). The density polynomial alone has huge Chebyshev coefficients (``\\sim 10^{10}``
  for `k=4`, `n=72`) that only cancel against the ``(1-x^2)^{k-1/2}`` factor.

Issues a warning if `precision` is too low for the cancellations in the monomial expansions.
"""
function _ChebyshevCoefficientsK76(lmax::Int64, nradial::Int64, k::Int64, precision::Int64)

    NcU, NcD = nradial + k, nradial + k - 1
    cU = zeros(Float64, nradial, NcU, lmax + 1)
    cD = zeros(Float64, nradial, NcD, lmax + 1)

    maxexp = 0 # Largest binary exponent of the monomial coefficients
    setprecision(BigFloat, precision) do
        yU, TU = _ChebyshevNodesK76(NcU)
        yD, TD = _ChebyshevNodesK76(NcD)
        for l = 0:lmax, n = 0:nradial-1 # ATTENTION, indices start at l=0 and n=0
            a = _PotentialMonomialsK76(k, l, n)       # in s = (1+y)/2
            cU[n+1, :, l+1] .= Float64.(_ChebyshevInterpolationK76([_HornerK76(a, (1 + y) / 2) for y in yU], TU))
            b = _DensityMonomialsK76(k, l, n)         # in 1 - s = (1-y)/2
            cD[n+1, :, l+1] .= Float64.(_ChebyshevInterpolationK76([_HornerK76(b, (1 - y) / 2) * ((1 - y) / 2)^(k - 1) for y in yD], TD))
            # coefficients beyond the polynomial degrees (n+k for U, n+k-1 for D) are exactly
            # zero: remove the BigFloat round-off
            cU[n+1, n+k+2:end, l+1] .= 0.0
            cD[n+1, n+k+1:end, l+1] .= 0.0
            maxexp = max(maxexp, exponent(maximum(abs, a)), exponent(maximum(abs, b)))
        end
    end

    # The basis elements are O(1): the cancellation loses ~maxexp bits out of `precision`
    if maxexp + 64 > precision
        @warn "K76Basis: BigFloat precision ($precision bits) too low for nradial=$nradial, lmax=$lmax, kKA=$k. Use precision ≥ $(maxexp + 64)."
    end

    return cU, cD
end


##################################################
# Exterior multipole series coefficients
##################################################
"""
    _GaussLegendreK76(N, a, b)

Gauss-Legendre nodes and weights on ``[a,b]`` (Golub-Welsch algorithm).
"""
function _GaussLegendreK76(N::Int, a::Float64, b::Float64)
    β = [q / sqrt(4q^2 - 1) for q = 1:N-1]
    F = eigen(SymTridiagonal(zeros(N), β))
    x = F.values
    w = 2 .* F.vectors[1, :] .^ 2
    return (b - a) / 2 .* x .+ (a + b) / 2, (b - a) / 2 .* w
end

"""
    _ExteriorCoefficientsK76(cD, lmax, nradial, nmoments, nquad)

Coefficients `cE[n+1, m+1, l+1]` of the dimensionless exterior potential series,
``U^\\ell_n(x > 1) = -\\sqrt{G/r_b}\\, x^{-(\\ell+1)} \\sum_m \\mathrm{cE}_{n,m} x^{-2m}``, i.e.
``\\mathrm{cE}_{n,m} = 2\\pi \\frac{(1/2)_\\ell}{\\ell!} c_m \\mu_{n,m}`` with the moments
``\\mu_{n,m} = \\int_0^1 d_n(x)\\, x^{\\ell+2m+1} \\mathrm{d}x`` of the dimensionless density ``d_n``.

The moments are computed with `nquad` Gauss-Legendre nodes after the change of variable
``x = \\sin\\theta``, which makes the integrand smooth:
``d_n(x)\\, x^{\\ell+2m+1} \\mathrm{d}x = \\sin^{2\\ell+1}\\theta \\cos^2\\theta\\, \\tilde{P}_n(\\sin^2\\theta) \\sin^{2m}\\theta\\, \\mathrm{d}\\theta``.
"""
function _ExteriorCoefficientsK76(cD::Array{Float64,3}, lmax::Int64, nradial::Int64,
                                   nmoments::Int64, nquad::Int64)

    cE = zeros(Float64, nradial, nmoments, lmax + 1)

    θ, wθ = _GaussLegendreK76(nquad, 0.0, π / 2)
    s = sin.(θ) .^ 2
    q, b1, b2 = zeros(nradial), zeros(nradial), zeros(nradial)
    Dn = zeros(nradial, nquad)          # weights × dimensionless density × x
    pw = zeros(nquad)                   # sin^(2m)θ
    for l = 0:lmax # ATTENTION, index starts at l=0
        for i = 1:nquad
            _ClenshawK76!(q, view(cD, :, :, l + 1), 2s[i] - 1, b1, b2)
            Dn[:, i] .= wθ[i] * sin(θ[i])^(2l + 1) * cos(θ[i])^2 .* q
        end
        # Laplace-coefficient prefactors 2π (1/2)_l/l! c_m
        pref = 2π * prod((0.5 + j) / (j + 1) for j = 0:l-1; init=1.0)
        c = 1.0
        fill!(pw, 1.0)
        for m = 0:nmoments-1
            if m > 0
                c *= (m - 0.5) * (l + m - 0.5) / ((l + m) * m)
                pw .*= s
            end
            mul!(view(cE, :, m+1, l+1), Dn, pw, pref * c, 0.0)
        end
    end

    return cE
end


##################################################
# Float64 evaluation
##################################################
"""
    _ClenshawK76!(out, c, y, b1, b2)

Clenshaw recurrence for all radial indices at once:
`out[n] = Σ_j c[n,j] T_{j-1}(y)`. `b1` and `b2` are workspaces of length `size(c,1)`.
"""
@inline function _ClenshawK76!(out::AbstractVector{Float64}, c::AbstractMatrix{Float64}, y::Float64,
                                b1::AbstractVector{Float64}, b2::AbstractVector{Float64})
    fill!(b1, 0.0); fill!(b2, 0.0)
    nr, Nc = size(c)
    @inbounds for j = Nc:-1:2
        for n = 1:nr
            t = c[n, j] + 2y * b1[n] - b2[n]
            b2[n] = b1[n]; b1[n] = t
        end
    end
    @inbounds for n = 1:nr
        out[n] = c[n, 1] + y * b1[n] - b2[n]
    end
    return out
end

"""
    _ClenshawK76(c, y)

Clenshaw recurrence for a single radial index: `Σ_j c[j] T_{j-1}(y)`.
Same operations as `_ClenshawK76!`, without workspaces.
"""
@inline function _ClenshawK76(c::AbstractVector{Float64}, y::Float64)
    b1, b2 = 0.0, 0.0
    @inbounds for j = length(c):-1:2
        b1, b2 = c[j] + 2y * b1 - b2, b1
    end
    return @inbounds c[1] + y * b1 - b2
end

"""
    _ExteriorNtermsK76(t, M)

Number of terms of the exterior series in ``t = x^{-2}`` to keep (at most `M`):
enough for ``t^m < 10^{-16}``.
"""
@inline function _ExteriorNtermsK76(t::Float64, M::Int64)
    (t >= 1.0) && return M
    q = log(1e-16) / log(t) + 1.0
    return (q >= M) ? M : max(1, ceil(Int64, q))
end

"""
    _ExteriorSeriesK76!(out, cE, l, x)

Dimensionless exterior multipole series, for all radial indices at once:
`out[n] = x^-(l+1) Σ_m cE[n,m] x^-2m`, with `cE` the `l` slice of the basis `cE` array.
"""
function _ExteriorSeriesK76!(out::AbstractVector{Float64}, cE::AbstractMatrix{Float64},
                              l::Int64, x::Float64)
    t = 1.0 / (x * x)
    nr, M = size(cE)
    mstar = _ExteriorNtermsK76(t, M)
    fill!(out, 0.0)
    @inbounds for m = mstar:-1:1
        for n = 1:nr
            out[n] = out[n] * t + cE[n, m]
        end
    end
    out .*= x^(-(l + 1))
    return out
end

"""
    _ExteriorSeriesK76(cE, l, x)

Dimensionless exterior multipole series for a single radial index:
`x^-(l+1) Σ_m cE[m] x^-2m`.
"""
function _ExteriorSeriesK76(cE::AbstractVector{Float64}, l::Int64, x::Float64)
    t = 1.0 / (x * x)
    mstar = _ExteriorNtermsK76(t, length(cE))
    res = 0.0
    @inbounds for m = mstar:-1:1
        res = res * t + cE[m]
    end
    return res * x^(-(l + 1))
end


##################################################
# Computation of the potential basis elements
##################################################
"""
    tabUl!(basis::K76Basis, l, r)

Fills `basis.tabUl` with the Kalnajs (1976) potential basis elements
``U^\\ell_n(r)``, for `0 ≤ n ≤ nradial-1`.

For `r > rb`, the elements are computed from the exterior multipole series if
`basis.exterior == 1`, and set to zero otherwise (as for `K76Basis`).

# Warning
> l=0 is index 1, n=0 is index 1.
"""
function tabUl!(basis::K76Basis,
                l::Int64, r::Float64)

    x    = r / basis.rb                    # Dimensionless radius
    dimU = - sqrt(basis.G / basis.rb)      # Potential basis element dimensional prefactor
    tab  = basis.tabUl

    if x <= 1.0
        _ClenshawK76!(tab, view(basis.cU, :, :, l + 1), 2x * x - 1, basis.wb1, basis.wb2)
        tab .*= dimU * x^l
    elseif basis.exterior == 1
        _ExteriorSeriesK76!(tab, view(basis.cE, :, :, l + 1), l, x)
        tab .*= dimU
    else
        fill!(tab, 0.0)
    end

    return nothing
end

"""
    getUln(basis::K76Basis, l, n, r)

Kalnajs (1976) potential basis element ``U^\\ell_n(r)``.

Unlike [`tabUl!`](@ref), does not modify `basis.tabUl`.
"""
function getUln(basis::K76Basis,
                l::Int64, n::Int64, r::Float64)

    x    = r / basis.rb                    # Dimensionless radius
    dimU = - sqrt(basis.G / basis.rb)      # Potential basis element dimensional prefactor

    if x <= 1.0
        return dimU * x^l * _ClenshawK76(view(basis.cU, n + 1, :, l + 1), 2x * x - 1)
    elseif basis.exterior == 1
        return dimU * _ExteriorSeriesK76(view(basis.cE, n + 1, :, l + 1), l, x)
    else
        return 0.0
    end
end


##################################################
# Computation of the density basis elements
##################################################
"""
    tabDl!(basis::K76Basis, l, r)

Fills `basis.tabDl` with the Kalnajs (1976) density basis elements
``D^\\ell_n(r)``, for `0 ≤ n ≤ nradial-1` (zero for `r ≥ rb`).

# Warning
> l=0 is index 1, n=0 is index 1.
"""
function tabDl!(basis::K76Basis,
                l::Int64, r::Float64)

    x   = r / basis.rb                     # Dimensionless radius
    tab = basis.tabDl

    if x < 1.0
        _ClenshawK76!(tab, view(basis.cD, :, :, l + 1), 2x * x - 1, basis.wb1, basis.wb2)
        tab .*= x^l * sqrt(1.0 - x * x) / sqrt(basis.G * basis.rb^3)
    else
        fill!(tab, 0.0)
    end

    return nothing
end

"""
    getDln(basis::K76Basis, l, n, r)

Kalnajs (1976) density basis element ``D^\\ell_n(r)`` (zero for `r ≥ rb`).

Unlike [`tabDl!`](@ref), does not modify `basis.tabDl`.
"""
function getDln(basis::K76Basis,
                l::Int64, n::Int64, r::Float64)

    x = r / basis.rb                       # Dimensionless radius

    if x < 1.0
        return x^l * sqrt(1.0 - x * x) / sqrt(basis.G * basis.rb^3) *
               _ClenshawK76(view(basis.cD, n + 1, :, l + 1), 2x * x - 1)
    else
        return 0.0
    end
end
