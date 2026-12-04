using AstroBasis

using Test

# Shared test tools (quadrature, common interface tests)
include("utils.jl")

# Reference bases, for the regression values
const G, rb = 1., 1.
const ltest, nradial = 2, 5

# Bases with non-trivial parameters, for the common interface tests
const generic = (lmax=2, nradial=10, G=2., rb=1.5)

@testset "AstroBasis" begin
    # test spherical bases
    include("test_spherical.jl")

    # test razor thin disc bases
    include("test_razorthin.jl")
end
