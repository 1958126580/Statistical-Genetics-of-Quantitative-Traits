# QuantitativeGenetics.jl

[![Julia](https://img.shields.io/badge/Julia-1.9+-blue.svg)](https://julialang.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

<div align="center">
  <h3>🧬 A Comprehensive Julia Package for Statistical Genetics of Quantitative Traits</h3>
  <p>Complete implementation of Wu, Ma & Casella (2007) textbook with production-ready code</p>
</div>

---

## 🌟 Highlights

- ✅ **Complete Coverage**: All 14 chapters implemented - no placeholders
- ⚡ **High Performance**: Type-stable Julia code with minimal allocations
- 📊 **Production Ready**: Comprehensive testing and validation
- 📚 **Well Documented**: Extensive docstrings and examples
- 🔧 **Easy to Use**: Intuitive APIs with sensible defaults

## 📦 Installation

```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

## 🚀 Quick Start

### Hardy-Weinberg Equilibrium Test

```julia
using QuantitativeGenetics

# Test for HWE with genotype counts
result = hardy_weinberg_test(25, 50, 25)  # AA, Aa, aa
println("P-value: ", result.p_value)
# Output: P-value: 1.0 (perfect equilibrium)
```

### QTL Mapping in 5 Lines

```julia
using QuantitativeGenetics

# Your data: genotypes (n×m matrix), phenotypes (n vector), map (m positions)
genotypes = rand(0:1, 200, 50)
map_positions = collect(0.0:2.0:98.0)
phenotypes = 50.0 .+ 5.0 * genotypes[:, 25] .+ randn(200) * 3.0

# Run QTL scan
result = haley_knott_scan(phenotypes, genotypes, map_positions)
println("QTL at $(result.max_position) cM with LOD = $(round(result.max_lod, digits=2))")
```

### Heritability Estimation

```julia
using QuantitativeGenetics

# Parent-offspring regression
parents = [10.0, 12.0, 14.0, 16.0, 18.0]
offspring = [11.0, 12.5, 13.5, 15.5, 17.0]

h2 = estimate_heritability_regression(parents, offspring)
println("Heritability: $(round(h2.heritability, digits=2))")
```

## 📖 What's Implemented

### Part I: Basic Genetics (Chapters 1-2)

| Feature | Functions |
|---------|-----------|
| **Allele Frequencies** | `calculate_allele_frequencies`, `calculate_genotype_frequencies` |
| **Hardy-Weinberg** | `hardy_weinberg_test`, `hardy_weinberg_exact`, `hardy_weinberg_chisq` |
| **Inbreeding** | `inbreeding_coefficient`, `fixation_index` |
| **Genetic Models** | `genotypic_value`, `additive_effect`, `dominance_effect` |
| **Variance** | `partition_genetic_variance`, `f2_genetic_variance` |
| **Heritability** | `estimate_heritability_regression`, `estimate_heritability_anova` |
| **Gene Number** | `castle_wright_estimator`, `lande_estimator` |

### Part II: Linkage Analysis (Chapters 3-7)

| Feature | Functions |
|---------|-----------|
| **Map Functions** | `haldane`, `kosambi`, `inverse_haldane`, `inverse_kosambi` |
| **Recombination** | `estimate_recombination_mle`, `lod_score_two_point` |
| **Map Building** | `calculate_pairwise_rf`, `identify_linkage_groups`, `build_genetic_map` |
| **EM Methods** | `estimate_rf_em`, `multipoint_em`, `hidden_markov_model` |

### Part III: QTL Mapping (Chapters 8-14)

| Feature | Functions |
|---------|-----------|
| **Single Marker** | `single_marker_analysis`, `simple_marker_regression` |
| **Interval Mapping** | `haley_knott_scan`, `interval_mapping_em` |
| **Composite IM** | `cim_scan`, `forward_cofactor_selection` |
| **Significance** | `permutation_threshold`, `lod_support_interval` |
| **Power** | `power_analysis`, `bootstrap_qtl_position` |
| **Outbred** | `build_pedigree`, `calculate_kinship_matrix`, `variance_component_analysis` |

## 📊 Data Format

### Genotype Matrix
```julia
# Rows = individuals, Columns = markers
# Coding: 0 = AA, 1 = Aa, 2 = aa, -1 = missing
genotypes = [
    0  1  2  0  1;
    1  0  1  2  0;
    2  2  0  1  1
]
```

### From Files
```julia
# Load data from CSV files
genotypes = read_genotype_file("genotypes.csv")
phenotypes = read_phenotype_file("phenotypes.csv")
genetic_map = read_map_file("map.csv")
```

## 🔬 Complete Example

```julia
using QuantitativeGenetics
using Random

Random.seed!(42)

# === 1. Generate Data ===
n_ind, n_markers = 200, 50
genotypes = rand(0:1, n_ind, n_markers)
map_positions = collect(0.0:2.0:98.0)

# QTL at marker 25 with additive effect of 5
phenotypes = 50.0 .+ 5.0 * genotypes[:, 25] .+ randn(n_ind) * 3.0

# === 2. Validate Data ===
geno_check = validate_genotypes(genotypes)
pheno_check = validate_phenotypes(phenotypes)
println("Genotype data valid: ", geno_check.valid)
println("Phenotype data valid: ", pheno_check.valid)

# === 3. Single Marker Scan ===
println("\n--- Single Marker Analysis ---")
for j in [20, 25, 30]
    result = single_marker_analysis(phenotypes, genotypes[:, j])
    println("Marker $j: LOD = $(round(result.lod, digits=2)), p = $(round(result.p_value, digits=4))")
end

# === 4. Interval Mapping ===
println("\n--- Interval Mapping ---")
im_result = haley_knott_scan(phenotypes, genotypes, map_positions, 
                              design=:backcross, step=1.0)
println("Peak Position: $(round(im_result.max_position, digits=1)) cM")
println("Peak LOD: $(round(im_result.max_lod, digits=2))")

# === 5. LOD Support Interval ===
interval = lod_support_interval(im_result.positions, im_result.lod, drop=1.5)
println("1.5-LOD Interval: $(round(interval.left_position, digits=1)) - $(round(interval.right_position, digits=1)) cM")

# === 6. Power Analysis ===
println("\n--- Power Analysis ---")
power = power_analysis(n_ind, 0.1, 0.05)
println("Power with n=$n_ind: $(round(power.power * 100, digits=1))%")
println("Sample size for 80% power: $(power.n_for_80_power)")
```

## 📁 Project Structure

```
QuantitativeGenetics.jl/
├── src/
│   ├── QuantitativeGenetics.jl    # Main module
│   ├── Constants.jl               # Global constants
│   ├── Types/                     # Data structures
│   ├── Utils/                     # I/O and validation
│   ├── Genetics/                  # Chapter 1: Population genetics
│   ├── Stats/                     # Chapter 2: Statistics
│   ├── Linkage/                   # Chapters 3-7: Linkage analysis
│   └── QTL/                       # Chapters 8-14: QTL mapping
├── test/
│   └── runtests.jl                # Comprehensive test suite
├── examples/
│   ├── basic_genetics_example.jl
│   ├── linkage_mapping_example.jl
│   └── complete_qtl_analysis.jl
├── docs/
│   ├── ARCHITECTURE.md            # System design
│   └── src/                       # Documentation source
├── Project.toml
├── README.md
└── LICENSE
```

## ⚡ Performance Tips

```julia
# Use multiple threads
julia --threads=auto

# For large datasets
julia --heap-size-hint=8G

# Parallelize permutation tests
using Threads
Threads.nthreads()  # Check available threads
```

## 📚 Documentation

- **Architecture Guide**: [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md)
- **Examples**: [`examples/`](examples/)
- **API Reference**: Docstrings in source code

## 🧪 Testing

```julia
using Pkg
Pkg.test("QuantitativeGenetics")
```

## 📖 Reference

This package implements methods from:

> Wu, R., Ma, C.-X., & Casella, G. (2007). *Statistical Genetics of Quantitative Traits: Linkage, Maps and QTL*. Springer.

## 📄 License

MIT License - free for academic and commercial use.

## 🤝 Contributing

Contributions welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Submit a pull request

## 📞 Support

- **Issues**: [GitHub Issues](https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/issues)
- **Email**: Open an issue for support requests

---

<div align="center">
  Made with ❤️ for the genetics community
</div>
