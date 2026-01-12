# QuantitativeGenetics.jl - Software Architecture & User Guide

## Table of Contents

1. [System Overview](#system-overview)
2. [Architecture Design](#architecture-design)
3. [Module Structure](#module-structure)
4. [Data Flow](#data-flow)
5. [API Reference](#api-reference)
6. [User Guide](#user-guide)
7. [Deployment Guide](#deployment-guide)
8. [Performance Optimization](#performance-optimization)
9. [Troubleshooting](#troubleshooting)

---

## 1. System Overview

### Purpose
QuantitativeGenetics.jl is a comprehensive Julia package for statistical genetics of quantitative traits, providing production-ready implementations of all methods from the authoritative textbook by Wu, Ma & Casella (2007).

### Key Features
- **Complete Coverage**: All 14 chapters implemented with no placeholders
- **High Performance**: Type-stable code optimized for Julia's JIT compiler
- **Extensible Design**: Modular architecture supporting custom extensions
- **User-Friendly**: Intuitive APIs with sensible defaults
- **Well-Documented**: Comprehensive docstrings and examples

### Target Users
- Geneticists and plant/animal breeders
- Bioinformaticians and computational biologists
- Researchers in quantitative trait analysis
- Students learning statistical genetics

---

## 2. Architecture Design

### Design Principles

```
┌─────────────────────────────────────────────────────────────────┐
│                    QuantitativeGenetics.jl                       │
├─────────────────────────────────────────────────────────────────┤
│  ┌──────────────────────────────────────────────────────────┐  │
│  │                   User-Facing Layer                       │  │
│  │  • High-level functions (haley_knott_scan, cim_scan)     │  │
│  │  • Sensible defaults for common use cases                 │  │
│  │  • Comprehensive result structures                        │  │
│  └──────────────────────────────────────────────────────────┘  │
│                              │                                   │
│  ┌──────────────────────────────────────────────────────────┐  │
│  │                   Algorithm Layer                         │  │
│  │  • EM algorithms, optimization routines                   │  │
│  │  • Statistical tests and likelihood functions             │  │
│  │  • Map construction algorithms                            │  │
│  └──────────────────────────────────────────────────────────┘  │
│                              │                                   │
│  ┌──────────────────────────────────────────────────────────┐  │
│  │                   Foundation Layer                        │  │
│  │  • Core types (Genotype, Marker, Population)             │  │
│  │  • Utility functions (I/O, validation)                   │  │
│  │  • Constants and configuration                           │  │
│  └──────────────────────────────────────────────────────────┘  │
└─────────────────────────────────────────────────────────────────┘
```

### Module Dependency Graph

```
QuantitativeGenetics (Main)
    │
    ├── Constants
    │
    ├── Types
    │   ├── GeneticsTypes
    │   ├── MapTypes
    │   ├── PopulationTypes
    │   └── ModelTypes
    │
    ├── Utils (depends on: Constants)
    │
    ├── Genetics (depends on: Types)
    │   ├── population_genetics
    │   ├── genetic_models
    │   ├── heritability
    │   └── gene_number
    │
    ├── Stats
    │   ├── likelihood
    │   ├── hypothesis
    │   └── model_selection
    │
    ├── Linkage (depends on: Types, Stats)
    │   ├── Basic
    │   ├── MapConstruction
    │   └── General
    │
    └── QTL (depends on: Types, Stats, Linkage)
        ├── Regression
        ├── MLE
        ├── ThresholdPrecision
        ├── Composite
        └── Outbred
```

---

## 3. Module Structure

### Core Modules

#### Constants (`src/Constants.jl`)
Global constants for numerical stability and algorithm convergence.

| Constant | Value | Description |
|----------|-------|-------------|
| `MIN_PROB` | 1e-10 | Minimum probability to avoid log(0) |
| `MAX_ITER` | 1000 | Default maximum iterations |
| `CONVERGENCE_TOL` | 1e-6 | Default convergence tolerance |

#### Types (`src/Types/`)
Core data structures for genetic data representation.

| Type | Description |
|------|-------------|
| `Allele` | Represents a genetic allele |
| `Genotype` | Represents a diploid genotype |
| `Marker` | Genetic marker with position |
| `GeneticMap` | Collection of ordered markers |
| `Population` | Collection of individuals |

#### Utils (`src/Utils/`)
Utility functions for I/O and validation.

| Function | Description |
|----------|-------------|
| `read_map_file` | Load genetic map from CSV/TSV |
| `read_genotype_file` | Load genotype matrix |
| `read_phenotype_file` | Load phenotype data |
| `validate_genotypes` | Check data quality |
| `validate_phenotypes` | Check phenotype data |

### Analysis Modules

#### Genetics (`src/Genetics/`)
Population genetics and quantitative genetic models.

| Category | Functions |
|----------|-----------|
| Frequencies | `calculate_allele_frequencies`, `calculate_genotype_frequencies` |
| HWE Testing | `hardy_weinberg_test`, `hardy_weinberg_exact` |
| Genotypic Values | `genotypic_value`, `additive_effect`, `dominance_effect` |
| Variance | `partition_genetic_variance`, `f2_genetic_variance` |
| Heritability | `estimate_heritability_regression`, `estimate_heritability_anova` |
| Gene Number | `castle_wright_estimator`, `lande_estimator` |

#### Linkage (`src/Linkage/`)
Linkage analysis and genetic map construction.

| Category | Functions |
|----------|-----------|
| Map Functions | `haldane`, `kosambi`, `inverse_haldane`, `inverse_kosambi` |
| Segregation | `test_mendelian_segregation`, `test_segregation_ratio` |
| Two-Point | `estimate_recombination_mle`, `lod_score_two_point` |
| Map Building | `calculate_pairwise_rf`, `build_genetic_map` |
| EM Methods | `estimate_rf_em`, `multipoint_em`, `hidden_markov_model` |

#### QTL (`src/QTL/`)
QTL mapping methods.

| Category | Functions |
|----------|-----------|
| Single Marker | `single_marker_analysis`, `simple_marker_regression` |
| Interval Mapping | `haley_knott_scan`, `interval_mapping_em` |
| CIM | `cim_scan`, `forward_cofactor_selection` |
| Threshold | `permutation_threshold`, `power_analysis` |
| Outbred | `build_pedigree`, `variance_component_analysis` |

---

## 4. Data Flow

### Typical Analysis Pipeline

```
┌─────────────────┐     ┌─────────────────┐     ┌─────────────────┐
│   Input Data    │────▶│    Validation   │────▶│   Preprocessing │
│  - Genotypes    │     │  - Check format │     │  - Missing data │
│  - Phenotypes   │     │  - QC metrics   │     │  - Filtering    │
│  - Genetic Map  │     │  - Report       │     │  - Transform    │
└─────────────────┘     └─────────────────┘     └─────────────────┘
                                                        │
        ┌───────────────────────────────────────────────┘
        ▼
┌─────────────────┐     ┌─────────────────┐     ┌─────────────────┐
│   Map Building  │────▶│    QTL Scan     │────▶│  Significance   │
│  - Linkage grps │     │  - IM or CIM    │     │  - Permutation  │
│  - Marker order │     │  - LOD profile  │     │  - Bootstrap CI │
│  - Distances    │     │  - Effects      │     │  - Power        │
└─────────────────┘     └─────────────────┘     └─────────────────┘
                                                        │
        ┌───────────────────────────────────────────────┘
        ▼
┌─────────────────┐
│    Results      │
│  - QTL table    │
│  - LOD plots    │
│  - Export       │
└─────────────────┘
```

### Data Format Specifications

#### Genotype Matrix
```
       M1  M2  M3  M4  M5
IND1   0   1   2   0   1
IND2   1   0   1   2   0
IND3   2   2   0   1   1

Coding:
  0 = Homozygote AA
  1 = Heterozygote Aa
  2 = Homozygote aa
 -1 = Missing data
```

#### Phenotype Vector
```
IND1: 105.3
IND2:  98.7
IND3: NaN    (missing)
IND4: 102.1
```

#### Genetic Map CSV
```csv
marker,chromosome,position
M1,1,0.0
M2,1,5.5
M3,1,12.3
```

---

## 5. User Guide

### Getting Started

#### Installation
```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

#### Basic Usage
```julia
using QuantitativeGenetics

# Load your data
genotypes = read_genotype_file("genotypes.csv")
phenotypes = read_phenotype_file("phenotypes.csv")
genetic_map = read_map_file("map.csv")

# Run QTL analysis
result = haley_knott_scan(
    phenotypes.trait1,
    genotypes.genotypes,
    genetic_map.position,
    design=:backcross
)

# View results
println("Maximum LOD: ", result.max_lod)
println("Peak position: ", result.max_position, " cM")
```

### Complete Workflow Example

```julia
using QuantitativeGenetics
using Random

Random.seed!(42)

# 1. Generate or load data
n_ind, n_markers = 200, 50
genotypes = rand(0:1, n_ind, n_markers)
map_positions = collect(0.0:2.0:98.0)
phenotypes = 50.0 .+ 5.0 * genotypes[:, 25] .+ randn(n_ind) * 3.0

# 2. Validate data
geno_check = validate_genotypes(genotypes)
pheno_check = validate_phenotypes(phenotypes)

if geno_check.valid && pheno_check.valid
    println("Data validation passed!")
end

# 3. Run QTL scan
scan = haley_knott_scan(phenotypes, genotypes, map_positions, 
                        design=:backcross, step=1.0)

# 4. Calculate significance threshold (optional - computationally intensive)
# threshold = permutation_threshold(phenotypes, genotypes, map_positions,
#                                   haley_knott_scan, n_perm=1000)

# 5. Get confidence interval
interval = lod_support_interval(scan.positions, scan.lod, drop=1.5)

# 6. Report results
println("QTL Analysis Results")
println("====================")
println("Peak Position: $(round(scan.max_position, digits=1)) cM")
println("Peak LOD: $(round(scan.max_lod, digits=2))")
println("1.5-LOD Interval: $(round(interval.left_position, digits=1)) - $(round(interval.right_position, digits=1)) cM")
println("Additive Effect: $(round(scan.max_effects.a, digits=2))")
```

---

## 6. Deployment Guide

### Production Deployment

#### System Requirements
- Julia 1.9 or higher (1.10+ recommended)
- 4GB RAM minimum (8GB+ for large datasets)
- 100MB disk space

#### Installation Steps
1. Install Julia from https://julialang.org/downloads/
2. Open Julia REPL
3. Install package:
```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

#### Performance Tuning
```julia
# Use multiple threads
julia --threads=auto

# Increase heap size for large datasets
julia --heap-size-hint=8G
```

### Docker Deployment

```dockerfile
FROM julia:1.10

WORKDIR /app

# Install package
RUN julia -e 'using Pkg; Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")'

# Precompile
RUN julia -e 'using QuantitativeGenetics'

COPY analysis.jl .
CMD ["julia", "analysis.jl"]
```

### HPC Cluster Deployment

```bash
#!/bin/bash
#SBATCH --job-name=qtl_analysis
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

module load julia/1.10

export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
julia analysis.jl
```

---

## 7. Performance Optimization

### Best Practices

1. **Preallocate Arrays**
```julia
# Good
result = zeros(n)
for i in 1:n
    result[i] = compute(i)
end

# Avoid
result = []
for i in 1:n
    push!(result, compute(i))
end
```

2. **Use Type Annotations**
```julia
function analyze(genotypes::Matrix{Int}, phenotypes::Vector{Float64})
    # Type-stable code
end
```

3. **Parallelize Permutation Tests**
```julia
using Threads
Threads.@threads for perm in 1:n_perm
    # Permutation analysis
end
```

### Memory Management
```julia
# Clear large intermediate results
result = nothing
GC.gc()

# Use views instead of copies
geno_subset = @view genotypes[:, selected_markers]
```

---

## 8. Troubleshooting

### Common Issues

| Issue | Solution |
|-------|----------|
| "Package not found" | Run `Pkg.update()` then reinstall |
| "Out of memory" | Use `--heap-size-hint` flag or reduce dataset |
| "Type error" | Ensure genotypes are Int, phenotypes are Float64 |
| "Convergence failure" | Increase `max_iter` or check data quality |
| "Singular matrix" | Check for collinear markers or missing data |

### Debug Mode
```julia
ENV["JULIA_DEBUG"] = "QuantitativeGenetics"
using QuantitativeGenetics
# Now shows debug messages
```

### Getting Help
- GitHub Issues: https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits/issues
- Documentation: See `docs/` folder
- Examples: See `examples/` folder

---

## License

MIT License - Free for academic and commercial use.

## Citation

```bibtex
@software{quantitativegenetics_jl,
  title = {QuantitativeGenetics.jl},
  author = {Statistical Genetics Team},
  year = {2026},
  url = {https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits}
}
```
