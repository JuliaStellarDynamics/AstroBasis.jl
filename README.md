
# AstroBasis.jl

[![image](https://github.com/JuliaStellarDynamics/AstroBasis.jl/actions/workflows/documentation.yml/badge.svg?branch=main)](https://juliastellardynamics.github.io/AstroBasis.jl/)
[![image](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliastellardynamics.github.io/AstroBasis.jl/dev/)
[![image](https://github.com/JuliaStellarDynamics/AstroBasis.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaStellarDynamics/AstroBasis.jl/actions/workflows/CI.yml)
[![image](https://img.shields.io/badge/julia-stable-blue)](https://github.com/JuliaStellarDynamics/AstroBasis.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/github/JuliaStellarDynamics/AstroBasis.jl/branch/main/graph/badge.svg?branch=main)](https://codecov.io/github/JuliaStellarDynamics/AstroBasis.jl?branch=main)
[![image](http://img.shields.io/badge/license-MIT-brightgreen.svg)](https://github.com/JuliaStellarDynamics/AstroBasis.jl/blob/main/LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fmnras%2Fstae732-blue.svg)](https://doi.org/10.1093/mnras/stae732)

`AstroBasis` is a Julia package evaluating biorthogonal potential-density basis elements – for spherical systems and razor-thin discs – through a common interface. It is tailored for linear response computations.

---
## Installation

[Install Julia](https://julialang.org/downloads/) (version 1.10 or later), then run
```
julia -e 'using Pkg; Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git")'
```

---
## Usage

```julia
using AstroBasis

# Clutton-Brock (1973) spherical basis: harmonic numbers 0 ≤ l ≤ 2, 5 radial elements (0 ≤ n ≤ 4)
basis = CB73Basis(lmax=2, nradial=5, G=1.0, rb=1.0)

# Single elements
l, n, r = 2, 3, 1.5
U = getUln(basis, l, n, r)  # potential element U^l_n(r)
D = getDln(basis, l, n, r)  # density element D^l_n(r)

# All the radial elements at once (stored in basis.tabUl and basis.tabDl)
tabUl!(basis, l, r)
tabDl!(basis, l, r)
```

All the bases share this interface, so they can be swapped without changing the rest of the code. The library ships with
- spherical bases: the Zhao (1996) family (`ZhaoBasis`), which includes the Clutton-Brock (1973) (`CB73Basis`) and Hernquist & Ostriker (1992) (`HernquistBasis`) bases;
- razor-thin disc bases: Clutton-Brock (1972) (`CB72Basis`) and Kalnajs (1976) (`K76Basis`).

See the [documentation](https://juliastellardynamics.github.io/AstroBasis.jl/) for the definitions, conventions and options of each basis.

---
## Examples

An introduction example is given in `examples/test_AstroBasis.jl`. Run it from a clone of the repository
```
git clone https://github.com/JuliaStellarDynamics/AstroBasis.jl.git
julia AstroBasis.jl/examples/test_AstroBasis.jl
```
or as a standalone file
```
wget https://raw.githubusercontent.com/JuliaStellarDynamics/AstroBasis.jl/main/examples/test_AstroBasis.jl
julia test_AstroBasis.jl
```
It sets up its own environment (with `Plots` and `LaTeXStrings`, the first run takes a few minutes), leaving your other environments untouched, and saves a plot of the Clutton-Brock (1973) potential elements next to the script.

![`Clutton-Brock (1973)`](examples/CluttonBrock73_original.png)

An interactive version is given in the notebook [`examples/test_AstroBasis.ipynb`](examples/test_AstroBasis.ipynb) (requires [`IJulia`](https://github.com/JuliaLang/IJulia.jl)).

---
## Uninstall

```
julia -e 'using Pkg; Pkg.rm("AstroBasis"); using Dates; Pkg.gc(collect_delay=Day(0))'
```
If you ran the example as a standalone file, also remove its environment: `rm -r ~/.julia/environments/AstroBasisExamples`.

---
## Citing

If you use `AstroBasis` in your research, please cite [Petersen et al. (2024), MNRAS, 530, 4378](https://doi.org/10.1093/mnras/stae732), where the library is presented as part of the [`LinearResponse.jl`](https://github.com/JuliaStellarDynamics/LinearResponse.jl) framework:
```bibtex
@article{Petersen2024,
    author = {Petersen, Michael S. and Roule, Mathieu and Fouvry, Jean-Baptiste and Pichon, Christophe and Tep, Kerwann},
    title = {Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl},
    journal = {Monthly Notices of the Royal Astronomical Society},
    volume = {530},
    number = {4},
    pages = {4378-4394},
    year = {2024},
    doi = {10.1093/mnras/stae732}
}
```

---
## Authors

Mike Petersen -  [@michael-petersen](https://github.com/michael-petersen) - michael.petersen@roe.ac.uk

Mathieu Roule -  [@MathieuRoule](https://github.com/MathieuRoule) - roule@iap.fr
