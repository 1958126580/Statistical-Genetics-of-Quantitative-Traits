# =============================================================================
# Gene Number Estimation Module
# Chapter 1: Basic Genetics - Estimation of Gene Number
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

using Statistics

export castle_wright_estimator, lande_estimator, 
       zeng_estimator, effective_factors

# =============================================================================
# Section 1.7: The Estimation of Gene Number
# =============================================================================

"""
    castle_wright_estimator(mean_P1::Float64, mean_P2::Float64,
                            var_F1::Float64, var_F2::Float64)

Estimate the minimum number of genes (effective factors) using the 
Castle-Wright formula.

# Mathematical Background
The Castle-Wright (1921) estimator:

n = (μ_P1 - μ_P2)² / (8 × V_s)

where:
- μ_P1, μ_P2 = means of the two parental lines
- V_s = segregational variance = V_F2 - V_F1

The F1 variance represents environmental variance (no genetic segregation),
while F2 variance includes both environmental and genetic segregation.

# Assumptions
1. All genes have equal effects
2. Alleles are fixed in opposite directions in parents
3. No dominance
4. No epistasis
5. All loci are unlinked

# Returns
Named tuple: (n_genes, segregational_variance, range)
"""
function castle_wright_estimator(mean_P1::Float64, mean_P2::Float64,
                                  var_F1::Float64, var_F2::Float64)
    # Range between parental means
    R = abs(mean_P1 - mean_P2)
    
    # Segregational (genetic) variance
    # V_s = V_F2 - V_F1 = V_G
    V_s = var_F2 - var_F1
    
    if V_s <= 0.0
        return (n_genes=0.0, segregational_variance=0.0, range=R,
                warning="Negative segregational variance - no genetic segregation detected")
    end
    
    # Castle-Wright formula
    n = R^2 / (8.0 * V_s)
    
    return (n_genes=n, segregational_variance=V_s, range=R, warning=nothing)
end

"""
    castle_wright_with_dominance(mean_P1::Float64, mean_P2::Float64,
                                  mean_F1::Float64, mean_F2::Float64,
                                  var_F1::Float64, var_F2::Float64)

Extended Castle-Wright estimator accounting for dominance.

# Mathematical Background
When there is dominance, the simple formula underestimates n.
A correction factor based on dominance ratio can be applied:

n = R² / [8 × V_s × (1 + (d/a)²/2)]

where d/a is estimated from the F1 deviation from the midparent.

# Returns
Named tuple with corrected estimate
"""
function castle_wright_with_dominance(mean_P1::Float64, mean_P2::Float64,
                                       mean_F1::Float64, mean_F2::Float64,
                                       var_F1::Float64, var_F2::Float64)
    # Basic estimates
    R = abs(mean_P1 - mean_P2)
    V_s = var_F2 - var_F1
    
    if V_s <= 0.0
        return (n_genes=0.0, n_genes_corrected=0.0, dominance_ratio=0.0,
                warning="Negative segregational variance")
    end
    
    # Midparent value
    midparent = (mean_P1 + mean_P2) / 2.0
    
    # Dominance deviation
    d = mean_F1 - midparent
    
    # Additive effect estimate (half the range between parents)
    a = R / 2.0
    
    # Dominance ratio
    d_over_a = a != 0.0 ? abs(d / a) : 0.0
    
    # Uncorrected estimate
    n_uncorrected = R^2 / (8.0 * V_s)
    
    # Correction factor for dominance (1 + (d/a)²/2)
    correction = 1.0 + (d_over_a^2) / 2.0
    
    # Corrected estimate
    n_corrected = R^2 / (8.0 * V_s * correction)
    
    return (n_genes=n_uncorrected, n_genes_corrected=n_corrected,
            dominance_ratio=d_over_a, correction_factor=correction,
            warning=nothing)
end

"""
    lande_estimator(mean_P1::Float64, mean_P2::Float64,
                    var_P1::Float64, var_P2::Float64,
                    var_F1::Float64, var_F2::Float64)

Estimate gene number using Lande's (1981) method.

# Mathematical Background
Lande's estimator accounts for environmental variance in the parents:

n = R² / [8 × (V_F2 - V̄_E)]

where V̄_E = (V_P1 + V_P2 + 2V_F1) / 4 is the pooled environmental variance.

This provides a less biased estimate when parental lines are not
genetically identical (have some residual heterozygosity).

# Returns
Named tuple with Lande's estimate
"""
function lande_estimator(mean_P1::Float64, mean_P2::Float64,
                         var_P1::Float64, var_P2::Float64,
                         var_F1::Float64, var_F2::Float64)
    R = abs(mean_P1 - mean_P2)
    
    # Pooled environmental variance
    V_E = (var_P1 + var_P2 + 2.0 * var_F1) / 4.0
    
    # Segregational variance
    V_s = var_F2 - V_E
    
    if V_s <= 0.0
        return (n_genes=0.0, segregational_variance=0.0, 
                environmental_variance=V_E, warning="Negative segregational variance")
    end
    
    # Lande's estimate
    n = R^2 / (8.0 * V_s)
    
    return (n_genes=n, segregational_variance=V_s, 
            environmental_variance=V_E, warning=nothing)
end

"""
    zeng_estimator(mean_P1::Float64, mean_P2::Float64,
                   var_F2::Float64, var_BC1::Float64, var_BC2::Float64)

Estimate gene number using Zeng's (1992) method with backcross data.

# Mathematical Background
Using backcross variances provides additional information:

For backcross to P1: V_BC1 = (1/4)(a - d)² × n + V_E
For backcross to P2: V_BC2 = (1/4)(a + d)² × n + V_E

Combined with F2 variance, this allows estimation of both n and d/a.

# Returns
Named tuple with estimates
"""
function zeng_estimator(mean_P1::Float64, mean_P2::Float64,
                        var_F2::Float64, var_BC1::Float64, var_BC2::Float64)
    R = abs(mean_P1 - mean_P2)
    
    # Sum and difference of backcross variances
    V_sum = var_BC1 + var_BC2
    V_diff = var_BC1 - var_BC2
    
    # Estimate gene number (simplified, assuming V_E from BC average)
    # This is a approximation; full method requires iterative solution
    V_s = var_F2 - (var_BC1 + var_BC2) / 2.0
    
    if V_s <= 0.0
        return (n_genes=0.0, warning="Cannot estimate - invalid variance structure")
    end
    
    n = R^2 / (8.0 * V_s)
    
    return (n_genes=n, var_BC_average=(var_BC1+var_BC2)/2.0, warning=nothing)
end

"""
    effective_factors(actual_n::Int, heritability::Float64)

Calculate the effective number of factors detectable given sample size.

# Mathematical Background
The "effective" number of factors is influenced by:
1. The distribution of effect sizes (some genes have larger effects)
2. Linkage between loci
3. Sample size and statistical power

For a given sample size N and heritability h², the minimum detectable
effect size determines how many actual genes can be detected.

# Returns
Discussion of effective factors concept
"""
function effective_factors(actual_n::Int, heritability::Float64)
    # This is primarily an explanatory function
    # In practice, QTL mapping detects "effective factors" not individual genes
    
    return (
        note="The Castle-Wright estimator provides a MINIMUM estimate of gene number.",
        reasons=[
            "1. Genes with opposite effects cancel out",
            "2. Linked genes act as single factors",
            "3. Genes with small effects may not reach detection threshold",
            "4. Epistasis can inflate or deflate the estimate"
        ],
        interpretation="If Castle-Wright gives n=5, the actual number is likely ≥ 5"
    )
end

"""
    bootstrap_gene_number(data::NamedTuple, n_boot::Int=1000)

Bootstrap confidence interval for gene number estimate.

# Arguments
- `data`: NamedTuple with fields :P1, :P2, :F1, :F2 (each a Vector of phenotypes)
- `n_boot`: Number of bootstrap samples

# Returns
Named tuple with bootstrap CI
"""
function bootstrap_gene_number(data::NamedTuple, n_boot::Int=1000)
    estimates = Float64[]
    
    for _ in 1:n_boot
        # Resample each generation
        P1_boot = data.P1[rand(1:length(data.P1), length(data.P1))]
        P2_boot = data.P2[rand(1:length(data.P2), length(data.P2))]
        F1_boot = data.F1[rand(1:length(data.F1), length(data.F1))]
        F2_boot = data.F2[rand(1:length(data.F2), length(data.F2))]
        
        # Calculate estimate
        result = castle_wright_estimator(mean(P1_boot), mean(P2_boot),
                                         var(F1_boot), var(F2_boot))
        
        if result.n_genes > 0
            push!(estimates, result.n_genes)
        end
    end
    
    if isempty(estimates)
        return (estimate=0.0, ci_lower=0.0, ci_upper=0.0, n_valid=0)
    end
    
    sort!(estimates)
    n_valid = length(estimates)
    ci_lower = estimates[max(1, Int(floor(0.025 * n_valid)))]
    ci_upper = estimates[min(n_valid, Int(ceil(0.975 * n_valid)))]
    
    return (estimate=median(estimates), ci_lower=ci_lower, ci_upper=ci_upper, 
            n_valid=n_valid)
end
