#=
Tools shared by the tests of all bases.
=#

##################################################
# Quadrature
##################################################
# Changes of variable r(θ), θ ∈ [0, π/2], making the integrands smooth.
# Each returns (r, dr/dθ).
compactmap(θ, rb) = (rb * sin(θ), rb * cos(θ))               # r ∈ [0, rb]
tanmap(θ, rb)     = (rb * tan(θ), rb / cos(θ)^2)             # r ∈ [0, ∞)
tan2map(θ, rb)    = (rb * tan(θ)^2, 2rb * tan(θ) / cos(θ)^2) # r ∈ [0, ∞)

# Biorthonormality weights: ∫ weight(r) U_p(r) D_q(r) dr = -δ_pq
discweight(r)      = 2π * r     # razor-thin discs
sphericalweight(r) = r^2        # spherical systems

"""
    gram(basis, l, rmap, weight; N=1000)

Matrix `M[p,q] = ∫ weight(r) U_l^p(r) D_l^q(r) dr` (computed with getUln/getDln and `N`
Gauss-Legendre nodes in θ, with `(r, dr/dθ) = rmap(θ, rb)`). It is `-I` for a
biorthonormal basis.
"""
function gram(basis, l::Int, rmap, weight; N::Int=1000)
    θ, w = AstroBasis._GaussLegendreK76(N, 0.0, π / 2 - 1e-12)
    nr = basis.nradial
    M = zeros(nr, nr)
    for i in eachindex(θ)
        r, drdθ = rmap(θ[i], basis.rb)
        U = [getUln(basis, l, n, r) for n = 0:nr-1]
        D = [getDln(basis, l, n, r) for n = 0:nr-1]
        M .+= (weight(r) * drdθ * w[i]) .* (U * transpose(D))
    end
    return M
end

"Largest deviation from biorthonormality, `max |M + I|`."
biorthoerror(M) = maximum(abs(M[p, q] + (p == q)) for p in axes(M, 1), q in axes(M, 2))


##################################################
# Tables vs single elements
##################################################
"""
    tabgetdiscrepancy(basis, tab!, table, get, radii)

Largest relative difference between the table filled by `tab!(basis, l, r)` (field
`table` of the basis) and the elements `get(basis, l, n, r)`, over `0 ≤ l ≤ lmax`,
`0 ≤ n ≤ nradial-1` and `r ∈ radii`.
"""
function tabgetdiscrepancy(basis, tab!, table::Symbol, get, radii)
    err = 0.0
    for l = 0:basis.lmax, r in radii
        tab!(basis, l, r)
        tabvalues = copy(getfield(basis, table))
        getvalues = [get(basis, l, n, r) for n = 0:basis.nradial-1]
        scale = maximum(abs, getvalues)
        (scale > 0.0) && (err = max(err, maximum(abs, tabvalues - getvalues) / scale))
    end
    return err
end


##################################################
# Common tests
##################################################
"`@test cond`, or `@test_broken cond` for a known bug (`broken=true`)."
test_or_broken(cond::Bool, broken::Bool) = broken ? (@test_broken cond) : (@test cond)

"""
    test_common_interface(basis; dimension, name, rmap, weight, radii, broken...)

Tests shared by all bases:
- dimension and name,
- consistency between `tabUl!`/`getUln` and `tabDl!`/`getDln`,
- biorthonormality, ∫ weight(r) U_p(r) D_q(r) dr = -δ_pq (integral mapped with `rmap`),
for every azimuthal/harmonic index `0 ≤ l ≤ lmax`.

Known bugs are flagged with `brokentabU`, `brokentabD` and `brokenortho`.
"""
function test_common_interface(basis;
                               dimension::Int, name::String, rmap, weight,
                               radii=(0.01, 0.5, 0.99, 1.0, 1.01, 2.0, 10.0) .* basis.rb,
                               brokentabU::Bool=false, brokentabD::Bool=false, brokenortho::Bool=false)
    @testset "interface" begin
        @test AstroBasis.dimension(basis) == dimension
        @test getparameters(basis)["name"] == name
        @test length(basis.tabUl) == basis.nradial
        @test length(basis.tabDl) == basis.nradial
    end
    @testset "tabUl!/getUln and tabDl!/getDln consistency" begin
        test_or_broken(tabgetdiscrepancy(basis, tabUl!, :tabUl, getUln, radii) < 1e-12, brokentabU)
        test_or_broken(tabgetdiscrepancy(basis, tabDl!, :tabDl, getDln, radii) < 1e-12, brokentabD)
    end
    @testset "biorthonormality" begin
        for l = 0:basis.lmax
            test_or_broken(biorthoerror(gram(basis, l, rmap, weight)) < 1e-12, brokenortho)
        end
    end
end
