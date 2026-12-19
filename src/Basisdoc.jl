#####
# Common functions of the bases
#
# A basis is a structure, subtype of SphericalBasis (3d) or RazorThinBasis (2d), with the
# mandatory fields name, lmax, nradial, G, rb, tabUl and tabDl (see docs/src/common.md),
# defining methods of the four functions below.
#####

"""
    getUln(basis, l, n, r)

Potential basis element ``U^{\\ell}_n(r)``, for the harmonic (or azimuthal) number
`0 ≤ l ≤ basis.lmax` and the radial number `0 ≤ n ≤ basis.nradial-1`, at radius `r`.
"""
function getUln end

"""
    getDln(basis, l, n, r)

Density basis element ``D^{\\ell}_n(r)``, for the harmonic (or azimuthal) number
`0 ≤ l ≤ basis.lmax` and the radial number `0 ≤ n ≤ basis.nradial-1`, at radius `r`.
"""
function getDln end

"""
    tabUl!(basis, l, r)

Fills `basis.tabUl` with the potential basis elements ``U^{\\ell}_n(r)`` at radius `r`,
for the harmonic (or azimuthal) number `0 ≤ l ≤ basis.lmax` and all the radial numbers
`0 ≤ n ≤ basis.nradial-1` (element `n` at index `n+1`).

Overwriting `basis.tabUl` avoids repeated memory allocations.
"""
function tabUl! end

"""
    tabDl!(basis, l, r)

Fills `basis.tabDl` with the density basis elements ``D^{\\ell}_n(r)`` at radius `r`,
for the harmonic (or azimuthal) number `0 ≤ l ≤ basis.lmax` and all the radial numbers
`0 ≤ n ≤ basis.nradial-1` (element `n` at index `n+1`).

Overwriting `basis.tabDl` avoids repeated memory allocations.
"""
function tabDl! end
