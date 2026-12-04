using Documenter, AstroBasis

makedocs(sitename = "AstroBasis.jl",
         pages=[
                "Home" => "index.md",
                "Quickstart" => "quickstart.md",
                "Common Interface" => "common.md",
                "Bases" => "bases.md"
               ],
         format = Documenter.HTML(prettyurls=false))

# push_preview: pull requests get a preview at previews/PR<number>, removed when the pull
# request is closed or merged (see .github/workflows/docpreviewcleanup.yml)
deploydocs(repo="github.com/JuliaStellarDynamics/AstroBasis.jl",
           devbranch="main",
           push_preview=true)