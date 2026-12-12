using MotivicHomotopy
using Documenter

DocMeta.setdocmeta!(MotivicHomotopy, :DocTestSetup, :(using MotivicHomotopy); recursive=true)

makedocs(;
    modules=[MotivicHomotopy],
    authors="The MotivicHomotopy.jl contributors",
    sitename="MotivicHomotopy.jl",
    format=Documenter.HTML(;
        canonical="https://JuliaMotivicHomotopy.github.io/MotivicHomotopy.jl/stable",
        edit_link="dev",
        sidebar_sitename=false,
        assets=["assets/favicon.ico"],
    ),
    # The sidebar. Each category is a folder of docs/src; CONTRIBUTING.md
    # says which category a new page belongs to.
    pages=[
        "Home" => "index.md",
        "Guide" => [
            "Conventions and base fields" => "guide/conventions.md",
            "Forms over number fields" => "guide/number_fields.md",
            "Certified computation" => "guide/certified.md",
        ],
        "Reference" => [
            "Classes and ring operations" => "reference/classes.md",
            "Building and decomposing forms" => "reference/building.md",
            "Invariants and classification" => "reference/invariants.md",
            "Étale algebras and transfer" => "reference/etale.md",
            "Arithmetic methods" => "reference/arithmetic.md",
            "Computing A¹-Brouwer degrees" => "reference/degrees.md",
        ],
        "Internals" => [
            "Koprowski–Rothkegel algorithms" => "internals/koprowski_rothkegel.md",
        ],
        "Bibliography" => "references.md",
        "Version history" => "history.md",
    ],
    # The examples in docstrings are captured REPL sessions, not run at build
    # time (they require Oscar to be loaded and exact display matching).
    doctest=false,
    # Every exported name must appear in the manual.
    checkdocs=:exports,
)

# Each branch's documentation is built from that branch's code: `main`, which
# holds the released code, is published at /stable, and `dev`, the development
# branch, at /dev. Other builds (pull requests, tags, local builds) are not
# deployed.
const DOCS_FOLDERS = Dict("main" => "stable", "dev" => "dev")
const BUILD_BRANCH = replace(get(ENV, "GITHUB_REF", ""), r"^refs/heads/" => "")

if haskey(DOCS_FOLDERS, BUILD_BRANCH)
    deploydocs(;
        repo="github.com/JuliaMotivicHomotopy/MotivicHomotopy.jl",
        devbranch=BUILD_BRANCH,
        devurl=DOCS_FOLDERS[BUILD_BRANCH],
        versions=["stable" => "stable", "dev" => "dev"],
    )
end
