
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

### Kalnajs (1976)
The basis elements are evaluated in a numerically stable way, and are accurate at
all radial orders. The density elements vanish beyond the basis radius `rb`; by
default (`exterior=1`) the potential elements are also computed there. Use
`exterior=0` to set them to zero beyond `rb` instead.

```@docs
AstroBasis.K76Basis
```
