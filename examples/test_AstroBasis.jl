########################################
# Setting up the environment
########################################
using Pkg
if isfile(joinpath(@__DIR__, "Project.toml"))
    # Cloned repository: examples environment, with the local AstroBasis
    # (see [sources] in examples/Project.toml)
    Pkg.activate(@__DIR__)
    VERSION < v"1.11" && Pkg.develop(path=joinpath(@__DIR__, "..")) # [sources] needs Julia ≥ 1.11
    Pkg.instantiate()
else
    # Standalone file (e.g. downloaded with wget): dedicated shared environment
    # (~/.julia/environments/AstroBasisExamples), AstroBasis from GitHub
    Pkg.activate("AstroBasisExamples"; shared=true)
    Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git")
    Pkg.add(["Plots", "LaTeXStrings"])
end

########################################
# Importing the necessary libraries
########################################
import AstroBasis
using Plots
using LaTeXStrings

########################################
# Handling directory location
########################################
cd(@__DIR__()) # Setting pwd to the directory where the example file is located

########################################
# Running the code
########################################
# Creating the basis
println("Creating the basis ... ")
G, rb = 1., 1.
ltest, nradial = 2, 5
basis = AstroBasis.CB73Basis(lmax=ltest,nradial=nradial,G=G, rb=rb)


# Points (rescaled radius)
println("Compute basis values ... ")
nx = 200
rmin, rmax = 0., 3.
tabx = collect(LinRange(rmin/basis.rb,rmax/basis.rb,nx))

# Compute the values of the potential basis elements and store them
tabU = zeros(nradial,nx) # Storage for the basis values
for j = 1:nx
    # Compute all the basis elements values at a given location r (the result is stored in basis.tabUl)
    AstroBasis.tabUl!(basis,ltest,tabx[j]*basis.rb)
    # Store them in tabU
    for i = 1:nradial
        tabU[i,j] = basis.tabUl[i]
    end
end

# Plot the curves
println("Plotting ... ")
labels = reshape(["n="*string(k) for k=0:nradial-1],(1,nradial)) # Needs to be a row
plU=plot(tabx, transpose(tabU), title = "Potential basis elements: Clutton-Brock (1973)",label=labels)
xlabel!(plU, L"$r / r_{\mathrm{b}}$")
ylabel!(plU, L"$U^{\ell}_n (r)\quad \ell=$"*string(ltest))
savefig(plU,"CluttonBrock73.png")
println("The plot has been saved in the same folder as this example script under the name 'CluttonBrock73.png'.")
