using Documenter, AstroBasis

########################################
# Quick start page, generated from the README
########################################
# docs/src/quickstart.md and docs/src/assets/CluttonBrock73_original.png are generated here
# (and ignored by git): edit README.md and the examples instead.
const REPO = "https://github.com/JuliaStellarDynamics/AstroBasis.jl"
root = joinpath(@__DIR__, "..")

readme = read(joinpath(root, "README.md"), String)
# Keep the README from its first section (drop the title and badges)
readme = readme[findfirst("## Installation", readme)[1]:end]
# Reference figure of the example: copied next to the documentation pages
mkpath(joinpath(@__DIR__, "src", "assets"))
cp(joinpath(root, "examples", "CluttonBrock73_original.png"),
   joinpath(@__DIR__, "src", "assets", "CluttonBrock73_original.png"); force=true)
readme = replace(readme, "](examples/CluttonBrock73_original.png)" => "](assets/CluttonBrock73_original.png)")
# Other links to the repository files (outside docs/): point to GitHub
readme = replace(readme, "](examples/" => "]($REPO/blob/main/examples/")

write(joinpath(@__DIR__, "src", "quickstart.md"), "# Quick start\n\n" * readme)

########################################
# Documentation
########################################
makedocs(sitename = "AstroBasis.jl",
         pages=[
                "Home" => "index.md",
                "Quick start" => "quickstart.md",
                "Common interface" => "common.md",
                "Bases" => "bases.md"
               ],
         format = Documenter.HTML(prettyurls=false))

# push_preview: pull requests get a preview at previews/PR<number>, removed when the pull
# request is closed or merged (see .github/workflows/docpreviewcleanup.yml)
deploydocs(repo="github.com/JuliaStellarDynamics/AstroBasis.jl",
           devbranch="main",
           push_preview=true)
