# =============================================================================
# QuantitativeGenetics.jl - Installation and Deployment Guide
# =============================================================================

# INSTALLATION GUIDE

## System Requirements

- **Julia**: Version 1.9 or higher (recommended: 1.10+)
- **Operating System**: Windows, macOS, or Linux
- **Memory**: Minimum 4GB RAM (8GB+ recommended for large datasets)
- **Disk Space**: ~100MB for package and dependencies

## Quick Installation

### From GitHub (Recommended)

```julia
using Pkg
Pkg.add(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

### Development Installation

For development and contribution:

```julia
using Pkg
Pkg.develop(url="https://github.com/1958126580/Statistical-Genetics-of-Quantitative-Traits")
```

### Local Installation

If you have downloaded the source code:

```julia
using Pkg
Pkg.develop(path="/path/to/QuantitativeGenetics.jl")
```

## Verifying Installation

After installation, verify the package works correctly:

```julia
using QuantitativeGenetics
using Test

# Basic functionality test
result = hardy_weinberg_test(25, 50, 25)
@test result.p_value > 0.99

println("✓ QuantitativeGenetics.jl installed successfully!")
```

## Dependencies

The package automatically installs these dependencies:

| Package | Purpose |
|---------|---------|
| Distributions.jl | Statistical distributions |
| CSV.jl | File I/O |
| DataFrames.jl | Data manipulation |
| Statistics | Statistical functions |
| LinearAlgebra | Matrix operations |
| SpecialFunctions.jl | Gamma, beta functions |
| StatsBase.jl | Statistical utilities |
| HypothesisTests.jl | Statistical tests |
| Optim.jl | Optimization |
| NLopt.jl | Nonlinear optimization |

## Troubleshooting

### Common Issues

1. **Package not found**
   ```julia
   Pkg.update()
   Pkg.resolve()
   ```

2. **Dependency conflicts**
   ```julia
   Pkg.status()
   Pkg.gc()
   ```

3. **Precompilation errors**
   ```julia
   Pkg.precompile()
   ```

## Updating

To update to the latest version:

```julia
using Pkg
Pkg.update("QuantitativeGenetics")
```

## Uninstalling

```julia
using Pkg
Pkg.rm("QuantitativeGenetics")
```
