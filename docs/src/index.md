# QuantitativeGenetics.jl

Welcome to the documentation for **QuantitativeGenetics.jl**, a comprehensive Julia package implementing all methods from Wu, Ma & Casella (2007) *"Statistical Genetics of Quantitative Traits: Linkage, Maps and QTL"*.

## Overview

This package provides production-ready implementations of:

- **Population genetics**: Allele frequencies, Hardy-Weinberg equilibrium, inbreeding
- **Quantitative genetic models**: Additive, dominance, epistatic effects
- **Heritability estimation**: ANOVA, regression, REML methods
- **Linkage analysis**: Map functions, recombination estimation, map construction
- **QTL mapping**: Single marker, interval mapping, composite interval mapping
- **Threshold analysis**: Permutation testing, bootstrap confidence intervals
- **Outbred pedigrees**: Kinship matrices, variance components, mixed models

## Quick Start

```julia
using QuantitativeGenetics

# Hardy-Weinberg equilibrium test
result = hardy_weinberg_test(25, 50, 25)
println("p-value: ", result.p_value)

# Heritability estimation
h2 = estimate_heritability_regression(parents, offspring)

# QTL mapping
scan = haley_knott_scan(phenotypes, genotypes, map_positions)
println("Max LOD: ", scan.max_lod)
```

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

## Citation

If you use this package, please cite:

```bibtex
@book{wu2007statistical,
  title = {Statistical Genetics of Quantitative Traits},
  author = {Wu, Rongling and Ma, Chang-Xing and Casella, George},
  year = {2007},
  publisher = {Springer}
}
```

## Contents

```@contents
Pages = [
    "getting_started.md",
    "manual/chapter1_genetics.md",
    "api/genetics.md"
]
Depth = 2
```
