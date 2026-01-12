# QuantitativeGenetics.jl

[![Build Status](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/workflows/CI/badge.svg)](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/actions)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://1958126580.github.io/Statistical-Genetics-of-Quantitative-Traits/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**QuantitativeGenetics.jl** is a comprehensive, high-performance Julia package for statistical genetics of quantitative traits. It provides a complete implementation of all methods from the authoritative textbook:

> Wu, R., Ma, C.-X., & Casella, G. (2007). *Statistical Genetics of Quantitative Traits: Linkage, Maps and QTL*. Springer.

## 🌟 Features

This package implements **all 14 chapters** of the textbook, providing production-ready tools for:

### Part I: Basic Genetics & Statistics (Chapters 1-2)
- **Population Genetics**: Allele/genotype frequency estimation, Hardy-Weinberg equilibrium testing (χ², exact test)
- **Quantitative Genetic Models**: Additive, dominance, and epistatic effects; variance partitioning
- **Heritability Estimation**: Parent-offspring regression, ANOVA, REML
- **Gene Number Estimation**: Castle-Wright, Lande, Zeng estimators
- **Statistical Methods**: MLE, likelihood ratio tests, EM algorithm, model selection (AIC/BIC)

### Part II: Linkage Analysis (Chapters 3-7)
- **Map Functions**: Haldane, Kosambi, Carter-Falconer (with inverses)
- **Two-Point Analysis**: Recombination fraction estimation, LOD scores
- **Three-Point Analysis**: Gene ordering, interference estimation
- **Multipoint Analysis**: Hidden Markov model approach
- **Map Construction**: Linkage group identification, marker ordering (seriation, ripple)
- **Experimental Designs**: Backcross, F2, RIL, Doubled Haploids

### Part III: QTL Mapping (Chapters 8-14)
- **Single Marker Analysis**: ANOVA, regression-based tests
- **Interval Mapping (IM)**: Haley-Knott regression, EM algorithm (MLE)
- **Composite Interval Mapping (CIM)**: Forward/backward/stepwise cofactor selection
- **Threshold Analysis**: Permutation testing for genome-wide significance
- **Precision Analysis**: Bootstrap confidence intervals, power calculations
- **Outbred Pedigrees**: Kinship matrices, Haseman-Elston regression, variance components

## 📦 Installation

```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

Or in package mode (press `]`):
```
add https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits
```

## 🚀 Quick Start

### Basic Genetics

```julia
using QuantitativeGenetics

# Calculate allele frequencies from genotype matrix
# Coding: 0=AA, 1=Aa, 2=aa
genotypes = [0 1 2; 1 0 1; 2 2 0]  # 3 individuals × 3 markers
freqs = calculate_allele_frequencies(genotypes)
println("Allele frequencies: ", freqs)

# Hardy-Weinberg Equilibrium test
n_AA, n_Aa, n_aa = 25, 50, 25
result = hardy_weinberg_test(n_AA, n_Aa, n_aa)
println("HWE p-value: ", result.p_value)

# Estimate heritability from parent-offspring data
parents = [10.0, 12.0, 14.0, 16.0, 18.0]
offspring = [11.0, 12.5, 13.5, 15.5, 17.0]
h2 = estimate_heritability_regression(parents, offspring)
println("Heritability: ", h2.heritability)
```

### Linkage Analysis

```julia
using QuantitativeGenetics

# Map function conversions
r = 0.15  # Recombination fraction
d_haldane = haldane(r)    # Convert to cM
d_kosambi = kosambi(r)
println("Haldane: $(d_haldane) cM, Kosambi: $(d_kosambi) cM")

# Test segregation ratio
observed = [24, 52, 24]  # Observed counts
result = test_mendelian_segregation(observed, [1, 2, 1])  # Expected 1:2:1
println("Segregation test p-value: ", result.p_value)

# Build genetic map from genotype data
genotypes = rand(0:1, 200, 50)  # 200 individuals, 50 markers
genetic_map = build_genetic_map(genotypes, design=:backcross)
println("Number of linkage groups: ", genetic_map.n_linkage_groups)
```

### QTL Mapping

```julia
using QuantitativeGenetics

# Generate example data
n_ind = 200
n_markers = 20
genotypes = rand(0:1, n_ind, n_markers)
map_positions = collect(0.0:5.0:95.0)

# Create phenotypes with a QTL effect at marker 10
phenotypes = 50.0 .+ 5.0 .* genotypes[:, 10] .+ randn(n_ind) .* 3.0

# Haley-Knott QTL scan
scan_result = haley_knott_scan(phenotypes, genotypes, map_positions)
println("Maximum LOD: ", scan_result.max_lod)
println("Peak position: ", scan_result.max_position, " cM")

# Get LOD support interval
interval = lod_support_interval(scan_result.positions, scan_result.lod, drop=1.5)
println("1.5-LOD interval: $(interval.left_position) - $(interval.right_position) cM")

# Composite Interval Mapping
cim_result = cim_scan(phenotypes, genotypes, map_positions)
println("CIM max LOD: ", cim_result.max_lod)
println("Number of cofactors: ", cim_result.n_cofactors)

# Power analysis
power = power_analysis(200, 0.1, 0.05)
println("Power to detect QTL: ", power.power)
println("Sample size for 80% power: ", power.n_for_80_power)
```

### Outbred Pedigree Analysis

```julia
using QuantitativeGenetics

# Build pedigree
ids = ["Sire", "Dam", "Off1", "Off2", "Off3"]
sires = ["", "", "Sire", "Sire", "Sire"]
dams = ["", "", "Dam", "Dam", "Dam"]

pedigree = build_pedigree(ids, sires, dams)

# Calculate kinship matrix
K = calculate_kinship_matrix(pedigree)
println("Kinship between siblings: ", K[3, 4])

# Variance component analysis (heritability)
phenotypes = [NaN, NaN, 105.0, 98.0, 102.0]
A = 2.0 * K  # Additive relationship matrix
vc = variance_component_analysis(phenotypes, A)
println("Heritability estimate: ", vc.heritability)
```

## 📚 Documentation

Comprehensive documentation is available:

- **API Reference**: Detailed documentation for all functions
- **Mathematical Background**: LaTeX-formatted explanations of algorithms
- **Tutorials**: Step-by-step Jupyter notebooks
- **Examples**: Real-world analysis workflows

Build documentation locally:
```julia
julia --project=docs/ docs/make.jl
```

## 🏗️ Package Structure

```
QuantitativeGenetics/
├── src/
│   ├── QuantitativeGenetics.jl   # Main module
│   ├── Constants.jl              # Global constants
│   ├── Types/                    # Core type definitions
│   │   ├── GeneticsTypes.jl      # Allele, Genotype
│   │   ├── MapTypes.jl           # Marker, GeneticMap
│   │   ├── PopulationTypes.jl    # Individual, Population
│   │   └── ModelTypes.jl         # QTL models
│   ├── Genetics/                 # Chapter 1
│   │   ├── population_genetics.jl
│   │   ├── genetic_models.jl
│   │   ├── heritability.jl
│   │   └── gene_number.jl
│   ├── Stats/                    # Chapter 2
│   │   ├── likelihood.jl
│   │   ├── hypothesis.jl
│   │   └── model_selection.jl
│   ├── Linkage/                  # Chapters 3-7
│   │   ├── Basic.jl
│   │   └── MapConstruction.jl
│   ├── QTL/                      # Chapters 8-14
│   │   ├── Regression.jl
│   │   ├── MLE.jl
│   │   ├── ThresholdPrecision.jl
│   │   ├── Composite.jl
│   │   └── Outbred.jl
│   └── Utils/                    # Utilities
├── test/
│   └── runtests.jl               # Comprehensive test suite
├── docs/                         # Documentation
└── examples/                     # Example scripts
```

## ⚡ Performance

The package is designed for production use with:

- **Type stability**: All core functions are type-stable for optimal JIT compilation
- **Memory efficiency**: Minimal allocations in hot loops
- **Vectorization**: SIMD-friendly array operations
- **Parallelization**: Multi-threaded permutation tests and bootstrap
- **GPU support**: Ready for CUDA.jl acceleration (planned)

## 🧪 Testing

Run the complete test suite:
```julia
using Pkg
Pkg.test("QuantitativeGenetics")
```

The test suite includes:
- Unit tests for all mathematical functions
- Integration tests for complete workflows
- Regression tests against published results
- Numerical accuracy validation

## 📖 Citation

If you use this package in your research, please cite:

```bibtex
@software{quantitativegenetics_jl,
  author = {Antigravity},
  title = {QuantitativeGenetics.jl: Statistical Genetics of Quantitative Traits},
  year = {2026},
  url = {https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits}
}
```

And the original textbook:

```bibtex
@book{wu2007statistical,
  title = {Statistical Genetics of Quantitative Traits: Linkage, Maps and QTL},
  author = {Wu, Rongling and Ma, Chang-Xing and Casella, George},
  year = {2007},
  publisher = {Springer}
}
```

## 📄 License

MIT License - see [LICENSE](LICENSE) for details.

## 🤝 Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Submit a pull request

## 📞 Support

- **Issues**: [GitHub Issues](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/issues)
- **Discussions**: [GitHub Discussions](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/discussions)
