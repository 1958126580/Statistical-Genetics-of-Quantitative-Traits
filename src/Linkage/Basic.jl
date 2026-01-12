# =============================================================================
# Basic Linkage Analysis Module
# Chapter 3: Linkage Analysis and Map Construction
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module Basic

using Statistics
using Distributions
using LinearAlgebra
using SpecialFunctions

export 
    # Map Functions
    haldane, kosambi, carter_falconer, morgan,
    inverse_haldane, inverse_kosambi, inverse_carter_falconer,
    # Segregation Testing
    test_mendelian_segregation, test_segregation_ratio,
    # Two-point Analysis
    estimate_recombination_mle, lod_score_two_point, 
    count_recombinants, lod_threshold,
    # Three-point Analysis
    three_point_order, double_crossover_frequency,
    # Multipoint Analysis
    multipoint_likelihood

# =============================================================================
# Section 3.1: Map Functions
# =============================================================================

"""
    haldane(r::Float64)

Convert recombination fraction to map distance using Haldane's map function.

# Mathematical Background
Haldane's function assumes no interference between crossovers:

d = -0.5 × ln(1 - 2r) × 100 cM

where r is the recombination fraction.

This corresponds to crossovers occurring as a Poisson process.

# Arguments
- `r`: Recombination fraction (0 ≤ r ≤ 0.5)

# Returns
Map distance in centiMorgans (cM)
"""
function haldane(r::Float64)
    if r < 0.0 || r > 0.5
        error("Recombination fraction must be between 0 and 0.5")
    end
    if r ≥ 0.5
        return Inf
    end
    return -50.0 * log(1.0 - 2.0 * r)
end

"""
    kosambi(r::Float64)

Convert recombination fraction to map distance using Kosambi's map function.

# Mathematical Background
Kosambi's function assumes complete interference at short distances:

d = 25 × ln[(1 + 2r) / (1 - 2r)] cM

The interference coefficient C = 2r for Kosambi's function.

# Returns
Map distance in centiMorgans (cM)
"""
function kosambi(r::Float64)
    if r < 0.0 || r > 0.5
        error("Recombination fraction must be between 0 and 0.5")
    end
    if r ≥ 0.5
        return Inf
    end
    return 25.0 * log((1.0 + 2.0 * r) / (1.0 - 2.0 * r))
end

"""
    carter_falconer(r::Float64)

Convert recombination fraction to map distance using Carter-Falconer function.

# Mathematical Background
An empirical function that fits mouse data well:

d = 12.5 × [tan⁻¹(2r) + 0.5 × ln((1+2r)/(1-2r))]

This provides intermediate interference between Haldane and Kosambi.

# Returns
Map distance in centiMorgans (cM)
"""
function carter_falconer(r::Float64)
    if r < 0.0 || r > 0.5
        error("Recombination fraction must be between 0 and 0.5")
    end
    if r ≥ 0.5
        return Inf
    end
    return 12.5 * (atan(2.0 * r) + 0.5 * log((1.0 + 2.0 * r) / (1.0 - 2.0 * r)))
end

"""
    morgan(r::Float64)

Convert recombination fraction to map distance using Morgan's function.

# Mathematical Background
The simplest map function (linear relationship):

d = r × 100 cM

Only valid for very small r (< 0.1).

# Returns
Map distance in centiMorgans (cM)
"""
function morgan(r::Float64)
    if r < 0.0 || r > 0.5
        error("Recombination fraction must be between 0 and 0.5")
    end
    return r * 100.0
end

"""
    inverse_haldane(d::Float64)

Convert map distance to recombination fraction using inverse Haldane function.

# Mathematical Background
r = 0.5 × (1 - e^(-2d/100))

# Arguments
- `d`: Map distance in centiMorgans

# Returns
Recombination fraction
"""
function inverse_haldane(d::Float64)
    if d < 0.0
        error("Map distance must be non-negative")
    end
    return 0.5 * (1.0 - exp(-2.0 * d / 100.0))
end

"""
    inverse_kosambi(d::Float64)

Convert map distance to recombination fraction using inverse Kosambi function.

# Mathematical Background
r = 0.5 × tanh(2d/100) = 0.5 × (e^(4d/100) - 1) / (e^(4d/100) + 1)

# Returns
Recombination fraction
"""
function inverse_kosambi(d::Float64)
    if d < 0.0
        error("Map distance must be non-negative")
    end
    return 0.5 * tanh(2.0 * d / 100.0)
end

"""
    inverse_carter_falconer(d::Float64; max_iter::Int=100, tol::Float64=1e-10)

Convert map distance to recombination fraction using inverse Carter-Falconer.

Uses Newton-Raphson iteration since no closed form exists.

# Returns
Recombination fraction
"""
function inverse_carter_falconer(d::Float64; max_iter::Int=100, tol::Float64=1e-10)
    if d < 0.0
        error("Map distance must be non-negative")
    end
    if d == 0.0
        return 0.0
    end
    
    # Initial guess using Haldane
    r = inverse_haldane(d)
    
    for _ in 1:max_iter
        f = carter_falconer(r) - d
        # Derivative of carter_falconer
        df = 12.5 * (2.0 / (1.0 + 4.0 * r^2) + 2.0 / (1.0 - 4.0 * r^2))
        
        r_new = r - f / df
        r_new = clamp(r_new, 0.0, 0.4999)
        
        if abs(r_new - r) < tol
            return r_new
        end
        r = r_new
    end
    
    return r
end

# =============================================================================
# Section 3.2: Mendelian Segregation Testing
# =============================================================================

"""
    test_mendelian_segregation(observed::Vector{Int}, expected_ratio::Vector{Int})

Test if observed genotype counts follow expected Mendelian ratios.

# Arguments
- `observed`: Vector of observed counts for each genotype class
- `expected_ratio`: Expected Mendelian ratio (e.g., [1,2,1] for F2)

# Mathematical Background
Chi-square goodness of fit test:
χ² = Σ (O_i - E_i)² / E_i

where E_i = N × (ratio_i / Σratio)

# Returns
Named tuple: (statistic, p_value, df, expected_counts)
"""
function test_mendelian_segregation(observed::Vector{Int}, expected_ratio::Vector{Int})
    @assert length(observed) == length(expected_ratio) "Vectors must be same length"
    
    n_total = sum(observed)
    ratio_sum = sum(expected_ratio)
    
    # Expected counts
    expected = [n_total * r / ratio_sum for r in expected_ratio]
    
    # Chi-square statistic
    chisq = sum((observed .- expected).^2 ./ expected)
    
    # Degrees of freedom
    df = length(observed) - 1
    
    # P-value
    p_value = ccdf(Chisq(df), chisq)
    
    return (statistic=chisq, p_value=p_value, df=df, expected_counts=expected)
end

"""
    test_segregation_ratio(n_class1::Int, n_class2::Int, expected_ratio::Float64=0.5)

Test 2-class segregation ratio (e.g., for backcross markers).

# Arguments
- `n_class1`, `n_class2`: Counts in each class
- `expected_ratio`: Expected proportion in class 1 (default 0.5)

# Returns
Named tuple with test results
"""
function test_segregation_ratio(n_class1::Int, n_class2::Int, expected_ratio::Float64=0.5)
    n_total = n_class1 + n_class2
    
    observed_ratio = n_class1 / n_total
    
    # Expected counts
    exp1 = n_total * expected_ratio
    exp2 = n_total * (1 - expected_ratio)
    
    # Chi-square
    chisq = (n_class1 - exp1)^2 / exp1 + (n_class2 - exp2)^2 / exp2
    
    # P-value (df = 1)
    p_value = ccdf(Chisq(1), chisq)
    
    return (statistic=chisq, p_value=p_value, observed_ratio=observed_ratio, 
            expected_ratio=expected_ratio, n_total=n_total)
end

# =============================================================================
# Section 3.3: Two-Point Linkage Analysis
# =============================================================================

"""
    count_recombinants(geno1::Vector{Int}, geno2::Vector{Int}; 
                        design::Symbol=:backcross)

Count recombinant and non-recombinant individuals between two markers.

# Arguments
- `geno1`, `geno2`: Genotype vectors (coded appropriately for design)
- `design`: :backcross or :f2

# Returns
Named tuple: (n_recombinant, n_nonrecombinant, n_total)
"""
function count_recombinants(geno1::Vector{Int}, geno2::Vector{Int}; 
                             design::Symbol=:backcross)
    @assert length(geno1) == length(geno2) "Genotype vectors must be same length"
    
    n_recomb = 0
    n_nonrecomb = 0
    n_valid = 0
    
    for i in 1:length(geno1)
        g1, g2 = geno1[i], geno2[i]
        
        # Skip missing data
        if g1 < 0 || g2 < 0
            continue
        end
        
        n_valid += 1
        
        if design == :backcross
            # For backcross: 0=AA, 1=Aa
            # Recombinant if genotypes differ
            if g1 != g2
                n_recomb += 1
            else
                n_nonrecomb += 1
            end
        elseif design == :f2
            # For F2: more complex due to heterozygotes
            # This is a simplification - full F2 requires phase consideration
            if g1 == g2
                n_nonrecomb += 1
            else
                n_recomb += 1
            end
        end
    end
    
    return (n_recombinant=n_recomb, n_nonrecombinant=n_nonrecomb, n_total=n_valid)
end

"""
    estimate_recombination_mle(n_recomb::Int, n_total::Int; design::Symbol=:backcross)

Maximum likelihood estimation of recombination fraction.

# Mathematical Background
For backcross:
    L(r) = r^R × (1-r)^(N-R)
    r̂ = R / N

For F2:
    More complex due to 9 genotype classes; requires EM algorithm
    for phase-unknown data.

# Arguments
- `n_recomb`: Number of recombinant gametes
- `n_total`: Total number of gametes
- `design`: :backcross or :f2

# Returns
Named tuple: (r_hat, se, ci_lower, ci_upper)
"""
function estimate_recombination_mle(n_recomb::Int, n_total::Int; design::Symbol=:backcross)
    if n_total == 0
        error("No data for recombination estimation")
    end
    
    if design == :backcross
        # Simple binomial MLE
        r_hat = n_recomb / n_total
        
        # Standard error (binomial)
        if r_hat > 0 && r_hat < 1
            se = sqrt(r_hat * (1 - r_hat) / n_total)
        else
            se = 0.0
        end
        
        # 95% confidence interval
        z = 1.96
        ci_lower = max(0.0, r_hat - z * se)
        ci_upper = min(0.5, r_hat + z * se)
        
    elseif design == :f2
        # F2 is more complex - simplified estimation
        # Full implementation would use EM algorithm
        r_hat = n_recomb / n_total
        se = sqrt(r_hat * (1 - r_hat) / n_total)
        ci_lower = max(0.0, r_hat - 1.96 * se)
        ci_upper = min(0.5, r_hat + 1.96 * se)
    else
        error("Unknown design: $design")
    end
    
    return (r_hat=r_hat, se=se, ci_lower=ci_lower, ci_upper=ci_upper, n=n_total)
end

"""
    lod_score_two_point(n_recomb::Int, n_total::Int, r::Float64)

Calculate LOD score for two-point linkage.

# Mathematical Background
LOD = log₁₀[L(r) / L(0.5)]
    = log₁₀[r^R × (1-r)^(N-R)] - log₁₀[0.5^N]
    = [R × log(r) + (N-R) × log(1-r) - N × log(0.5)] / log(10)

A LOD score of 3 is traditionally used as significance threshold
(corresponds to 1000:1 odds in favor of linkage).

# Arguments
- `n_recomb`: Number of recombinants
- `n_total`: Total number of individuals
- `r`: Recombination fraction to test

# Returns
LOD score
"""
function lod_score_two_point(n_recomb::Int, n_total::Int, r::Float64)
    if n_total == 0
        return 0.0
    end
    
    if r <= 0.0 || r >= 0.5
        return 0.0
    end
    
    n_nonrecomb = n_total - n_recomb
    
    # Log-likelihood at r
    ll_r = n_recomb * log(r) + n_nonrecomb * log(1.0 - r)
    
    # Log-likelihood at r = 0.5 (null hypothesis of no linkage)
    ll_null = n_total * log(0.5)
    
    # LOD score
    lod = (ll_r - ll_null) / log(10.0)
    
    return lod
end

"""
    lod_profile(n_recomb::Int, n_total::Int; r_range::Tuple=(0.001, 0.499), n_points::Int=100)

Calculate LOD profile across a range of recombination fractions.

# Returns
Named tuple: (r_values, lod_values, max_lod, r_at_max)
"""
function lod_profile(n_recomb::Int, n_total::Int; 
                      r_range::Tuple{Float64,Float64}=(0.001, 0.499), 
                      n_points::Int=100)
    r_values = range(r_range[1], r_range[2], length=n_points)
    lod_values = [lod_score_two_point(n_recomb, n_total, r) for r in r_values]
    
    max_idx = argmax(lod_values)
    
    return (r_values=collect(r_values), lod_values=lod_values, 
            max_lod=lod_values[max_idx], r_at_max=r_values[max_idx])
end

"""
    lod_threshold(alpha::Float64=0.05, df::Int=1)

Calculate LOD score threshold for given significance level.

# Mathematical Background
For a single test, LOD ≈ 3 corresponds to α ≈ 0.0001
For genome-wide significance, higher thresholds are needed.

Traditional thresholds:
- LOD = 3: suggestive linkage
- LOD = 4.4: genome-wide significance (for dense map)

# Returns
LOD threshold
"""
function lod_threshold(alpha::Float64=0.05, df::Int=1)
    # Chi-square to LOD conversion
    # LOD = χ² / (2 × ln(10))
    chi2_threshold = quantile(Chisq(df), 1 - alpha)
    lod = chi2_threshold / (2.0 * log(10.0))
    return lod
end

# =============================================================================
# Section 3.4: Three-Point Analysis
# =============================================================================

"""
    three_point_order(classes::Vector{Int}, class_labels::Vector{String})

Determine gene order from three-point test cross data.

# Arguments
- `classes`: Counts for each of 8 phenotype classes
- `class_labels`: Labels indicating allele combinations (e.g., ["ABC", "abc", ...])

# Mathematical Background
In a three-point test cross:
1. The rarest classes represent double crossovers
2. The middle gene is identified by which allele is different 
   between parental and double crossover classes

# Returns
Named tuple with inferred order and distances
"""
function three_point_order(classes::Vector{Int}, class_labels::Vector{String})
    @assert length(classes) == 8 "Three-point cross has 8 phenotype classes"
    @assert length(class_labels) == 8 "Need 8 class labels"
    
    n_total = sum(classes)
    
    # Sort to find parental (most common) and double crossover (least common)
    sorted_idx = sortperm(classes, rev=true)
    
    # Parental classes (two most common)
    parental_idx = sorted_idx[1:2]
    
    # Double crossover classes (two least common)
    dco_idx = sorted_idx[7:8]
    
    # Count double crossovers
    n_dco = classes[dco_idx[1]] + classes[dco_idx[2]]
    dco_freq = n_dco / n_total
    
    # The middle gene differs between parental and DCO classes
    parental_label = class_labels[parental_idx[1]]
    dco_label = class_labels[dco_idx[1]]
    
    # Find which position differs
    middle_pos = 0
    for i in 1:3
        if parental_label[i] != dco_label[i]
            middle_pos = i
            break
        end
    end
    
    return (parental_classes=parental_idx, 
            double_crossover_classes=dco_idx,
            dco_frequency=dco_freq,
            middle_gene_position=middle_pos,
            n_total=n_total)
end

"""
    double_crossover_frequency(r12::Float64, r23::Float64; interference::Float64=0.0)

Calculate expected double crossover frequency.

# Mathematical Background
Without interference: DCO = r₁₂ × r₂₃
With interference: DCO = r₁₂ × r₂₃ × (1 - c)

where c is the coefficient of coincidence.
Interference I = 1 - c

# Returns
Expected DCO frequency
"""
function double_crossover_frequency(r12::Float64, r23::Float64; interference::Float64=0.0)
    c = 1.0 - interference  # Coefficient of coincidence
    return r12 * r23 * c
end

# =============================================================================
# Section 3.5: Multipoint Analysis
# =============================================================================

"""
    multipoint_likelihood(genotypes::Matrix{Int}, recomb_fractions::Vector{Float64};
                           design::Symbol=:backcross)

Calculate log-likelihood for multipoint marker data.

# Arguments
- `genotypes`: Matrix of genotypes (individuals × markers)
- `recomb_fractions`: Vector of recombination fractions between adjacent markers
- `design`: :backcross or :f2

# Mathematical Background
For ordered markers 1, 2, ..., m with recombination fractions r₁, r₂, ..., r_{m-1}:

L = ∏ᵢ P(genotype_i | r₁, r₂, ..., r_{m-1})

Using the Markov property:
P(G₁, G₂, ..., G_m) = P(G₁) × P(G₂|G₁) × P(G₃|G₂) × ... × P(G_m|G_{m-1})

# Returns
Log-likelihood
"""
function multipoint_likelihood(genotypes::Matrix{Int}, recomb_fractions::Vector{Float64};
                                design::Symbol=:backcross)
    n_ind, n_markers = size(genotypes)
    
    @assert length(recomb_fractions) == n_markers - 1 "Need m-1 recomb fractions for m markers"
    
    log_lik = 0.0
    
    for i in 1:n_ind
        # Skip individuals with missing data
        if any(genotypes[i, :] .< 0)
            continue
        end
        
        # First marker probability
        if design == :backcross
            # Equal probability of each genotype class
            log_lik += log(0.5)
        end
        
        # Transition probabilities
        for j in 2:n_markers
            r = recomb_fractions[j-1]
            
            if genotypes[i, j] == genotypes[i, j-1]
                # Non-recombinant
                log_lik += log(1.0 - r)
            else
                # Recombinant
                log_lik += log(r)
            end
        end
    end
    
    return log_lik
end

end # module Basic
