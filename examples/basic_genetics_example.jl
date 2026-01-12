# =============================================================================
# Basic Genetics Example
# Demonstrates population genetics and heritability estimation
# =============================================================================

using QuantitativeGenetics
using Random
using Statistics

println("=" ^ 60)
println("QuantitativeGenetics.jl - Basic Genetics Example")
println("=" ^ 60)

Random.seed!(42)

# =============================================================================
# 1. Allele Frequency Calculation
# =============================================================================

println("\n--- 1. Allele Frequency Calculation ---\n")

# Create sample genotype data (100 individuals, 5 markers)
# Coding: 0=AA, 1=Aa, 2=aa
genotypes = rand(0:2, 100, 5)

# Calculate allele frequencies
freqs = calculate_allele_frequencies(genotypes)

println("Allele frequencies (frequency of 'a' allele):")
for (i, f) in enumerate(freqs)
    println("  Marker $i: $(round(f, digits=3))")
end

# =============================================================================
# 2. Hardy-Weinberg Equilibrium Testing
# =============================================================================

println("\n--- 2. Hardy-Weinberg Equilibrium Testing ---\n")

# Example 1: Perfect HWE (p=0.5)
println("Test 1: Perfect HWE (25 AA : 50 Aa : 25 aa)")
result1 = hardy_weinberg_test(25, 50, 25)
println("  Chi-square statistic: $(round(result1.statistic, digits=4))")
println("  P-value: $(round(result1.p_value, digits=4))")
println("  Conclusion: $(result1.p_value > 0.05 ? "HWE" : "Deviation from HWE")")

# Example 2: Deviation from HWE
println("\nTest 2: Excess homozygotes (40 AA : 20 Aa : 40 aa)")
result2 = hardy_weinberg_test(40, 20, 40)
println("  Chi-square statistic: $(round(result2.statistic, digits=4))")
println("  P-value: $(round(result2.p_value, digits=4))")
println("  Conclusion: $(result2.p_value > 0.05 ? "HWE" : "Deviation from HWE")")

# Example 3: Using exact test for small sample
println("\nTest 3: Small sample exact test (5 AA : 10 Aa : 5 aa)")
result3 = hardy_weinberg_exact(5, 10, 5)
println("  Exact P-value: $(round(result3.p_value, digits=4))")

# =============================================================================
# 3. Inbreeding Coefficient
# =============================================================================

println("\n--- 3. Inbreeding Coefficient ---\n")

# Different scenarios
scenarios = [
    (25, 50, 25, "Perfect HWE"),
    (40, 20, 40, "Excess homozygotes (inbreeding)"),
    (10, 80, 10, "Excess heterozygotes")
]

for (nAA, nAa, naa, desc) in scenarios
    F = inbreeding_coefficient(nAA, nAa, naa)
    println("$desc: F = $(round(F, digits=3))")
end

# =============================================================================
# 4. Genotypic Values and Genetic Variance
# =============================================================================

println("\n--- 4. Genotypic Values and Genetic Variance ---\n")

# Define QTL parameters
μ = 100.0  # Population mean
a = 10.0   # Additive effect
d = 3.0    # Dominance deviation

# Genotypic values
G_QQ = genotypic_value(0, μ, a, d)
G_Qq = genotypic_value(1, μ, a, d)
G_qq = genotypic_value(2, μ, a, d)

println("QTL Parameters:")
println("  μ (mean) = $μ")
println("  a (additive effect) = $a")
println("  d (dominance deviation) = $d")

println("\nGenotypic Values:")
println("  G(QQ) = $G_QQ")
println("  G(Qq) = $G_Qq")
println("  G(qq) = $G_qq")

# Variance partitioning (assume p = 0.5)
p = 0.5
var_result = partition_genetic_variance(p, a, d)

println("\nVariance Components (p = $p):")
println("  Additive variance (Va) = $(round(var_result.Va, digits=2))")
println("  Dominance variance (Vd) = $(round(var_result.Vd, digits=2))")
println("  Total genetic variance (Vg) = $(round(var_result.Vg, digits=2))")

# =============================================================================
# 5. Heritability Estimation
# =============================================================================

println("\n--- 5. Heritability Estimation ---\n")

# Example: Parent-offspring regression
n_families = 50
parent_values = randn(n_families) .* 10 .+ 100
h2_true = 0.6
offspring_values = h2_true .* parent_values .+ (1 - h2_true) .* (randn(n_families) .* 10 .+ 100)

h2_result = estimate_heritability_regression(parent_values, offspring_values)

println("Parent-Offspring Regression:")
println("  True h² = $h2_true")
println("  Estimated h² = $(round(h2_result.heritability, digits=3))")
println("  Standard Error = $(round(h2_result.se_heritability, digits=3))")
println("  R² = $(round(h2_result.r_squared, digits=3))")

# Broad-sense and narrow-sense heritability
Vg = 60.0  # Genetic variance
Va = 40.0  # Additive variance
Vp = 100.0 # Phenotypic variance

H2 = broad_sense_heritability(Vg, Vp)
h2 = narrow_sense_heritability(Va, Vp)

println("\nVariance-based Heritability:")
println("  Broad-sense H² = $(H2)")
println("  Narrow-sense h² = $(h2)")

# =============================================================================
# 6. Selection Response
# =============================================================================

println("\n--- 6. Selection Response ---\n")

# Breeder's equation
h2 = 0.5
S = 10.0  # Selection differential

R = selection_response(h2, S)

println("Selection Response (Breeder's Equation):")
println("  Heritability (h²) = $h2")
println("  Selection differential (S) = $S")
println("  Expected response (R) = h² × S = $R")

# =============================================================================
# 7. Gene Number Estimation
# =============================================================================

println("\n--- 7. Gene Number Estimation ---\n")

# Castle-Wright estimator
mean_P1 = 80.0   # Mean of parent 1
mean_P2 = 120.0  # Mean of parent 2
var_F1 = 25.0    # F1 variance (environmental only)
var_F2 = 50.0    # F2 variance (genetic + environmental)

cw_result = castle_wright_estimator(mean_P1, mean_P2, var_F1, var_F2)

println("Castle-Wright Estimator:")
println("  Parent 1 mean = $mean_P1")
println("  Parent 2 mean = $mean_P2")
println("  F1 variance = $var_F1")
println("  F2 variance = $var_F2")
println("  Range (R) = $(cw_result.range)")
println("  Segregational variance = $(cw_result.segregational_variance)")
println("  Estimated number of genes = $(round(cw_result.n_genes, digits=1))")

println("\n✓ Basic genetics example complete!")
