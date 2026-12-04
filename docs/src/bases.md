
# Bases

---
## Basis functions

`AstroBasis` currently offers the following bases.
### 3d (Spherical)
1. The Zhao (1996) family, indexed by a shape parameter α, which includes:
    - Clutton-Brock (1973) (α = 1/2), which is a match to the Plummer (1911) profile.
    - Hernquist & Ostriker (1992) (α = 1), which is a match to the Hernquist (1990) profile.

### 2d (Razor-Thin Discs)
1. Clutton-Brock (1972), which is a 2d match to a Plummer profile.
2. Kalnajs (1976), which is a spiral basis with a finite radial extension.

--

## Spherical bases

### Zhao (1996) family
All the spherical bases are members of the Zhao (1996) family, which share a single
implementation. `ZhaoBasis` gives access to any member of the family; `CB73Basis` and
`HernquistBasis` are its α = 1/2 and α = 1 members.

```@docs
AstroBasis.ZhaoBasis
```

### Clutton-Brock (1973)
```@docs
CB73Basis
```

### Hernquist (1992)
```@docs
AstroBasis.HernquistBasis
```


## Razor-thin bases

### Clutton-Brock (1972)
```@docs
AstroBasis.CB72Basis
```

#### Evaluation method

The elements are evaluated with closed forms in terms of Gegenbauer polynomials. These
closed forms are not written explicitly in Clutton-Brock (1972), but they follow directly
from its equations, as shown below. In this section, ``m`` is the azimuthal number of the
paper (`l` in the package) and ``r`` is the dimensionless radius (``r/r_b`` in the package).

**Definitions in the paper.** The potential and surface density pairs are split into
azimuthal and radial parts,
```math
\Phi^m_n(r,\vartheta) = -r^m e^{im\vartheta} \phi^m_n(r) \quad (2.22), \qquad
M^m_n(r,\vartheta) = \frac{1}{2\pi} r^m e^{im\vartheta} \mu^m_n(r) \quad (2.23),
```
with the biorthogonality integral
``I^m_n = -(n+2m)!/(n!\, 2^{2m+1})`` (2.19). The paper computes the radial parts with
```math
\phi^0_0 = \frac{1}{(1+r^2)^{1/2}} \;\; (4.3), \qquad
\phi^m_0 = \frac{2m-1}{1+r^2} \phi^{m-1}_0 \;\; (4.4), \qquad
\phi^m_n = \left(2+\frac{2m-1}{n}\right) \rho\, \phi^m_{n-1} - \left(1+\frac{2m-1}{n}\right) \phi^m_{n-2} \;\; (4.9),
```
with ``\rho = (r^2-1)/(r^2+1)`` (6.2), and obtains the density functions from the potential
functions of the next azimuthal number,
```math
\mu^m_n = \phi^{m+1}_n - \phi^{m+1}_{n-2} \quad (3.14).
```
This is the algorithm `CB72Basis` used to implement.

**Potential functions.** The Gegenbauer polynomials ``C^{\lambda}_n(y)`` satisfy, for any
argument ``y``, the three-term recurrence (see e.g. DLMF §18.9)
```math
n\, C^{\lambda}_n(y) = 2(n+\lambda-1)\, y\, C^{\lambda}_{n-1}(y) - (n+2\lambda-2)\, C^{\lambda}_{n-2}(y),
\qquad C^{\lambda}_0(y) = 1, \quad C^{\lambda}_1(y) = 2\lambda y.
```
Dividing by ``n`` and taking ``\lambda = m+1/2``, so that ``2(\lambda-1) = 2m-1``, it reads
```math
C^{m+1/2}_n(y) = \left(2+\frac{2m-1}{n}\right) y\, C^{m+1/2}_{n-1}(y) - \left(1+\frac{2m-1}{n}\right) C^{m+1/2}_{n-2}(y).
```
The argument ``y`` can be any number in ``[-1, 1]``: evaluated at ``y = \rho(r)``, this is the
recurrence (4.9), in which ``\rho`` plays the role of the argument of the polynomials.
Furthermore, the recurrence is linear with coefficients independent of the polynomials, so it
still holds after multiplying all its terms by a factor independent of ``n``, here
``f_m(r) = (2m-1)!!/(1+r^2)^{m+1/2}``: the functions ``f_m(r)\, C^{m+1/2}_n(\rho(r))`` satisfy (4.9).
Their first two terms are also those of the paper:
- ``n = 0``: ``f_m(r)\, C^{m+1/2}_0 = (2m-1)!!/(1+r^2)^{m+1/2}``, which is (4.3)-(4.4);
- ``n = 1``: ``f_m(r)\, C^{m+1/2}_1(\rho) = (2m+1)\,\rho\, \phi^m_0``, which is (4.6).

A two-term recurrence with the same two starting values gives the same sequence, hence, for all ``n``,
```math
\phi^m_n(r) = \frac{(2m-1)!!}{(1+r^2)^{m+1/2}}\, C^{m+1/2}_n(\rho), \qquad \rho = \frac{r^2-1}{r^2+1}.
```

**Density functions.** With the identity
``C^{\lambda+1}_n - C^{\lambda+1}_{n-2} = \frac{n+\lambda}{\lambda} C^{\lambda}_n`` (see e.g. DLMF §18.9),
the relation (3.14) becomes
```math
\mu^m_n(r) = \frac{(2m+1)!!}{(1+r^2)^{m+3/2}}\, \frac{n+m+1/2}{m+1/2}\, C^{m+1/2}_n(\rho):
```
the density functions are written with the same Gegenbauer polynomial as the potential
functions of the same azimuthal number.

**Normalisation.** Dividing the pairs by ``\sqrt{|I^m_n|}`` (2.19) and restoring the
dimensions (``G``, ``r_b``) gives the biorthonormal elements of the docstring above,
``2\pi \int_0^\infty r\, U^{\ell}_n D^{\ell}_{n'} \mathrm{d}r = -\delta_{nn'}``, with
``c^{\ell}_n = (2\ell-1)!!/\sqrt{|I^{\ell}_n|} = 2^{\ell+1/2}\sqrt{n!/(n+2\ell)!}\,(2\ell-1)!!``
and, for the density, the extra factor
``(2\ell+1)\,\frac{n+\ell+1/2}{\ell+1/2} = 2n+2\ell+1``.

**Comparison with the original algorithm.**

| | Original algorithm (Clutton-Brock 1972) | Current implementation |
|---|---|---|
| Starting value ``\phi^m_0`` | (4.3)-(4.4); ``(2m-1)!!`` computed as an integer product, which overflowed 64-bit integers for ``m \geq 18`` | ``(2\ell-1)!!`` folded into the prefactors ``c^{\ell}_n``, computed by a recurrence over ``\ell`` without overflow |
| Recurrence over ``n`` | (4.9) | the same recurrence (Gegenbauer, ``\lambda = \ell+1/2``), shared with the Zhao (1996) family bases |
| Density functions | (3.14): recurrence at azimuthal number ``\ell+1``, then differences (two recurrences for a single element) | same polynomial as the potential functions: one recurrence, factor ``2n+2\ell+1`` in the prefactors |
| Normalisation | applied after the recurrence | included in the prefactors |

Both give the same elements, up to round-off (this is checked in the tests against a direct
transcription of the equations of the paper). The closed form is however correct for all
azimuthal numbers, and evaluates the potential and density tables in a single pass each.

### Kalnajs (1976)
The basis elements are evaluated in a numerically stable way, and are accurate at
all radial orders. The density elements vanish beyond the basis radius `rb`; by
default (`exterior=1`) the potential elements are also computed there. Use
`exterior=0` to set them to zero beyond `rb` instead.

```@docs
AstroBasis.K76Basis
```
