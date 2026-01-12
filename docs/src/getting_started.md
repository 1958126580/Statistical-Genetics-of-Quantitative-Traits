# Getting Started

This guide will help you get started with QuantitativeGenetics.jl.

## Installation

### From GitHub

```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

### Development Version

```julia
using Pkg
Pkg.develop(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

## Basic Usage

### Loading the Package

```julia
using QuantitativeGenetics
```

### Data Format

The package uses standard Julia data structures:

- **Genotypes**: Integer matrices where rows are individuals and columns are markers
  - `0` = Homozygote AA
  - `1` = Heterozygote Aa  
  - `2` = Homozygote aa
  - `-1` = Missing data

- **Phenotypes**: Float64 vectors with one value per individual
  - `NaN` for missing phenotypes

- **Map positions**: Float64 vectors with cumulative positions in centiMorgans (cM)

### Example Analysis

```julia
using QuantitativeGenetics
using Random

Random.seed!(42)

# Simulate data
n_individuals = 200
n_markers = 20

# Generate random genotypes (backcross design)
genotypes = rand(0:1, n_individuals, n_markers)

# Map positions (5 cM spacing)
map_positions = collect(0.0:5.0:95.0)

# Simulate phenotypes with QTL at marker 10
qtl_effect = 5.0
phenotypes = 50.0 .+ qtl_effect .* genotypes[:, 10] .+ randn(n_individuals) .* 3.0

# Run QTL scan
result = haley_knott_scan(phenotypes, genotypes, map_positions, design=:backcross)

# View results
println("Maximum LOD score: ", result.max_lod)
println("Position of peak: ", result.max_position, " cM")

# Significance threshold (approximate)
threshold = lod_threshold(0.05)
println("Significance threshold: ", threshold)

if result.max_lod > threshold
    println("Significant QTL detected!")
end
```

## Getting Help

- Check the [API Reference](api/genetics.md) for detailed function documentation
- See [Tutorials](tutorials/basic_genetics.md) for step-by-step guides
- Report issues on [GitHub](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/issues)
