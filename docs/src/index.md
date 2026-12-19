# AstroBasis.jl

*Biorthogonal bases for galactic dynamics in Julia.*

`AstroBasis` evaluates biorthogonal potential-density basis elements, for spherical systems and razor-thin discs, through a [common interface](common.md), so that the bases can be swapped without changing the rest of the code. It is tailored for linear response computations (e.g. with [`LinearResponse.jl`](https://github.com/JuliaStellarDynamics/LinearResponse.jl)).

The available [bases](bases.md) are
- spherical: the Zhao (1996) family (`ZhaoBasis`), which includes the Clutton-Brock (1973) (`CB73Basis`) and Hernquist & Ostriker (1992) (`HernquistBasis`) bases;
- razor-thin discs: Clutton-Brock (1972) (`CB72Basis`) and Kalnajs (1976) (`K76Basis`).

See the [Quick start](quickstart.md) for installation, a first use and the examples.
