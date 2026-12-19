using Documenter, StellarAtmospheres

makedocs(;
    modules = [StellarAtmospheres],
    authors = "Paul Barrett and contributors",
    sitename = "StellarAtmospheres.jl",
    repo = Documenter.Remotes.GitHub("barrettp", "StellarAtmospheres.jl"),
    format = Documenter.HTML(; prettyurls = get(ENV, "CI", "false") == "true", edit_link = "main"),
    pages = [
        "Home" => "index.md",
        "Usage" => "usage.md",
        "Design" => "design.md",
        "Bugs and limitations" => "bugs.md",
        "Validation" => "validation.md",
        "Performance" => "performance.md",
    ],
    checkdocs = :none,          # there is no API reference yet
)

# publishes to the gh-pages branch: dev/ from main, a version and stable/ from a tag; does nothing outside CI
deploydocs(; repo = "github.com/barrettp/StellarAtmospheres.jl", devbranch = "main")
