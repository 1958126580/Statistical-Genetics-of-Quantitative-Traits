# ============================================================================
# QuantitativeGenetics.jl Documentation Build Script
# ============================================================================

push!(LOAD_PATH, "../src/")

using Documenter
using QuantitativeGenetics

DocMeta.setdocmeta!(
    QuantitativeGenetics, 
    :DocTestSetup, 
    :(using QuantitativeGenetics); 
    recursive=true
)

makedocs(
    sitename = "QuantitativeGenetics.jl",
    modules = [QuantitativeGenetics],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://1958126580.github.io/Statistical-Genetics-of-Quantitative-Traits",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Getting Started" => "getting_started.md",
        "Manual" => [
            "Part I: Basic Genetics" => [
                "Chapter 1: Population Genetics" => "manual/chapter1_genetics.md",
                "Chapter 2: Statistical Methods" => "manual/chapter2_statistics.md"
            ],
            "Part II: Linkage Analysis" => [
                "Chapters 3-7: Linkage & Maps" => "manual/chapters3_7_linkage.md"
            ],
            "Part III: QTL Mapping" => [
                "Chapters 8-11: QTL Methods" => "manual/chapters8_11_qtl.md",
                "Chapter 12: Threshold & Precision" => "manual/chapter12_threshold.md",
                "Chapter 13: Composite IM" => "manual/chapter13_cim.md",
                "Chapter 14: Outbred Pedigrees" => "manual/chapter14_outbred.md"
            ]
        ],
        "API Reference" => [
            "Types" => "api/types.md",
            "Genetics" => "api/genetics.md",
            "Statistics" => "api/statistics.md",
            "Linkage" => "api/linkage.md",
            "QTL Mapping" => "api/qtl.md",
            "Utilities" => "api/utils.md"
        ],
        "Tutorials" => [
            "Basic Genetics" => "tutorials/basic_genetics.md",
            "Linkage Mapping" => "tutorials/linkage_mapping.md",
            "QTL Analysis" => "tutorials/qtl_analysis.md"
        ],
        "Examples" => "examples.md"
    ],
    warnonly = [:missing_docs, :cross_references]
)

deploydocs(
    repo = "github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits.git",
    devbranch = "main"
)
