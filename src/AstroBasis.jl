module AstroBasis

using HDF5

# define an abstract Basis type; define a function to get the dimension for each basis type
abstract type AbstractAstroBasis end

"""
    dimension(basis)

Dimension of the basis: 2 for razor-thin disc bases (subtypes of `RazorThinBasis`),
3 for spherical bases (subtypes of `SphericalBasis`).
"""
dimension(basis::AbstractAstroBasis) = dimension(typeof(basis))


# split Basis types by dimension; specify the dimensionality for safety; correctly dispatch dimension for subtypes
abstract type RazorThinBasis <: AbstractAstroBasis end
dimension(::Type{<:RazorThinBasis}) = 2

abstract type SphericalBasis <: AbstractAstroBasis end
dimension(::Type{<:SphericalBasis}) = 3

# make dimension available
export dimension

# Documentation of the function needed in a basis
include("Utils/IO.jl")
export getparameters

# Documentation of the function needed in a basis
include("Basisdoc.jl")
export getUln,getDln,tabUl!,tabDl!

# Gegenbauer polynomials, shared by the Clutton-Brock (1972) and Zhao (1996) bases
include("Utils/Gegenbauer.jl")

# bring in the Zhao (1996) family of spherical bases
include("Zhao.jl")
export ZhaoBasis

# bring in the Clutton-Brock (1973) spherical basis (Zhao family, α = 1/2)
include("CB73.jl")
export CB73Basis

# bring in the Hernquist & Ostriker (1992) spherical basis (Zhao family, α = 1)
include("Hernquist.jl")
export HernquistBasis

# @IMPROVE, add Bessel basis

# @IMPROVE, add readers for EXP empirical bases

# bring in the Clutton-Brock (1972) disc basis
include("CB72.jl")
export CB72Basis

# bring in the Kalnajs (1976) disc basis
include("Kalnajs76.jl")
export K76Basis

end # module
