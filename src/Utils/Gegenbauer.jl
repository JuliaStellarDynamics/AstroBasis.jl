#=
Gegenbauer polynomials C_n^λ(ξ), shared by all the bases written in terms of them
(Clutton-Brock 1972, Zhao 1996 family).

They are computed through the upward three-term recurrence
    k C_k^λ = 2(k+λ-1) ξ C_{k-1}^λ - (k+2λ-2) C_{k-2}^λ,
starting from C_0^λ = 1 and C_1^λ = 2λξ, which is stable for ξ ∈ [-1, 1].
=#

"""
    _GegenbauerStep(λ, k, ξ, v1, v0)

One step of the upward recurrence of the Gegenbauer polynomials,
``k C^{\\lambda}_k = 2(k+\\lambda-1)\\xi C^{\\lambda}_{k-1} - (k+2\\lambda-2) C^{\\lambda}_{k-2}``:
returns ``C^{\\lambda}_k(\\xi)`` given `v1` ``= C^{\\lambda}_{k-1}(\\xi)`` and `v0` ``= C^{\\lambda}_{k-2}(\\xi)``
(starting from ``C^{\\lambda}_0 = 1`` and ``C^{\\lambda}_1 = 2\\lambda\\xi``).

This is the only implementation of the recurrence: all the basis elements use it.
The coefficients `2(k+λ-1)/k` and `(k+2λ-2)/k` do not depend on the polynomial values:
the division is kept out of the dependency chain of the recurrence, so that successive
steps can overlap.
"""
@inline function _GegenbauerStep(λ::Float64, k::Int64, ξ::Float64, v1::Float64, v0::Float64)
    invk = 1.0 / k
    return (2.0*(k + λ - 1.0)*invk) * ξ * v1 - ((k + 2.0*λ - 2.0)*invk) * v0
end

"""
    _Gegenbauer(λ, n, ξ)

Gegenbauer polynomial ``C^{\\lambda}_n(\\xi)`` (see `_GegenbauerStep`).
"""
function _Gegenbauer(λ::Float64, n::Int64, ξ::Float64)
    v0 = 1.0                    # n = 0
    (n == 0) && return v0
    v1 = 2.0*λ*ξ                # n = 1
    for k = 2:n
        v0, v1 = v1, _GegenbauerStep(λ, k, ξ, v1, v0)
    end
    return v1
end

"""
    _GegenbauerTable!(tab, pref, factor, λ, ξ)

Fills `tab[n+1] = pref[n+1] × factor × C^λ_n(ξ)` for `0 ≤ n ≤ length(tab)-1`, in a single
pass (Gegenbauer recurrence kept in registers, see `_GegenbauerStep`). `pref` holds the
prefactors of the basis elements for the considered harmonic (at least `length(tab)` of them).
"""
function _GegenbauerTable!(tab::AbstractVector{Float64}, pref::AbstractVector{Float64},
                           factor::Float64, λ::Float64, ξ::Float64)
    N = length(tab)
    (N == 0) && return tab
    checkbounds(pref, N)
    v0 = 1.0                    # n = 0
    @inbounds tab[1] = pref[1] * factor
    (N == 1) && return tab
    v1 = 2.0*λ*ξ                # n = 1
    @inbounds tab[2] = pref[2] * factor * v1
    @inbounds for k = 2:N-1
        v0, v1 = v1, _GegenbauerStep(λ, k, ξ, v1, v0)
        tab[k+1] = pref[k+1] * factor * v1
    end
    return tab
end
