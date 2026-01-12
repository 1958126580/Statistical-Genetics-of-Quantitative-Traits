# =============================================================================
# Heritability Estimation Module
# Chapter 1: Basic Genetics - Heritability and Its Estimation
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

using Statistics
using LinearAlgebra

export broad_sense_heritability, narrow_sense_heritability,
       estimate_heritability_anova, estimate_heritability_regression,
       estimate_heritability_ml, realized_heritability,
       selection_response, selection_differential

# =============================================================================
# Section 1.5: Heritability - Definitions
# =============================================================================

"""
    broad_sense_heritability(Vg::Float64, Vp::Float64)

Calculate broad-sense heritability H².

# Mathematical Background
H² = V_G / V_P

where:
- V_G = total genetic variance (V_A + V_D + V_I)
- V_P = phenotypic variance (V_G + V_E)

H² represents the proportion of phenotypic variance attributable 
to genetic differences among individuals.

# Returns
Broad-sense heritability (0 ≤ H² ≤ 1)
"""
function broad_sense_heritability(Vg::Float64, Vp::Float64)
    if Vp ≤ 0.0
        return 0.0
    end
    return clamp(Vg / Vp, 0.0, 1.0)
end

"""
    narrow_sense_heritability(Va::Float64, Vp::Float64)

Calculate narrow-sense heritability h².

# Mathematical Background
h² = V_A / V_P

where:
- V_A = additive genetic variance
- V_P = phenotypic variance

h² represents the proportion of phenotypic variance attributable 
to additive genetic effects. This determines the response to selection.

# Returns
Narrow-sense heritability (0 ≤ h² ≤ 1)
"""
function narrow_sense_heritability(Va::Float64, Vp::Float64)
    if Vp ≤ 0.0
        return 0.0
    end
    return clamp(Va / Vp, 0.0, 1.0)
end

# =============================================================================
# Section 1.5.1: Parent-Offspring Regression
# =============================================================================

"""
    estimate_heritability_regression(parent_values::Vector{Float64}, 
                                      offspring_values::Vector{Float64};
                                      regression_type::Symbol=:midparent)

Estimate narrow-sense heritability using parent-offspring regression.

# Arguments
- `parent_values`: Phenotypic values of parents
- `offspring_values`: Phenotypic values of offspring (means if multiple offspring)
- `regression_type`: :midparent, :single_parent, or :offspring_on_parent

# Mathematical Background
The regression of offspring on parent phenotypes estimates heritability:

For midparent regression:
    b_{OP} = Cov(O, MP) / Var(MP) = h²

For single parent regression:
    b_{OP} = Cov(O, P) / Var(P) = h²/2

Therefore:
    h² = 2b (single parent) or h² = b (midparent)

# Returns
Named tuple: (heritability, slope, intercept, se_heritability, r_squared)
"""
function estimate_heritability_regression(parent_values::Vector{Float64}, 
                                          offspring_values::Vector{Float64};
                                          regression_type::Symbol=:midparent)
    @assert length(parent_values) == length(offspring_values) "Parent and offspring vectors must be equal length"
    
    n = length(parent_values)
    
    if n < 3
        error("Need at least 3 parent-offspring pairs for regression")
    end
    
    # Remove any missing values (represented as NaN)
    valid_idx = .!(isnan.(parent_values) .| isnan.(offspring_values))
    x = parent_values[valid_idx]
    y = offspring_values[valid_idx]
    n_valid = length(x)
    
    # Calculate regression statistics
    x_mean = mean(x)
    y_mean = mean(y)
    
    # Covariance and variances
    cov_xy = sum((x .- x_mean) .* (y .- y_mean)) / (n_valid - 1)
    var_x = sum((x .- x_mean).^2) / (n_valid - 1)
    var_y = sum((y .- y_mean).^2) / (n_valid - 1)
    
    if var_x ≈ 0.0
        error("No variance in parent values")
    end
    
    # Regression slope
    slope = cov_xy / var_x
    intercept = y_mean - slope * x_mean
    
    # R-squared
    ss_total = sum((y .- y_mean).^2)
    y_pred = slope .* x .+ intercept
    ss_residual = sum((y .- y_pred).^2)
    r_squared = 1.0 - ss_residual / ss_total
    
    # Standard error of slope
    mse = ss_residual / (n_valid - 2)
    se_slope = sqrt(mse / sum((x .- x_mean).^2))
    
    # Convert slope to heritability based on regression type
    if regression_type == :midparent
        h2 = slope
        se_h2 = se_slope
    elseif regression_type == :single_parent
        h2 = 2.0 * slope
        se_h2 = 2.0 * se_slope
    elseif regression_type == :offspring_on_parent
        h2 = 2.0 * slope
        se_h2 = 2.0 * se_slope
    else
        error("Unknown regression type: $regression_type")
    end
    
    # Clamp to valid range
    h2 = clamp(h2, 0.0, 1.0)
    
    return (heritability=h2, slope=slope, intercept=intercept, 
            se_heritability=se_h2, r_squared=r_squared, n=n_valid)
end

# =============================================================================
# Section 1.5.2: ANOVA-Based Estimation (Sib Analysis)
# =============================================================================

"""
    estimate_heritability_anova(phenotypes::Vector{Vector{Float64}};
                                 design::Symbol=:half_sib)

Estimate heritability using ANOVA on family data.

# Arguments
- `phenotypes`: Vector of vectors, each inner vector contains phenotypes from one family
- `design`: :half_sib (paternal half-sibs) or :full_sib

# Mathematical Background
For half-sib design:
    σ²_B (between families) = (1/4) × V_A
    h² = 4 × σ²_B / (σ²_B + σ²_W)

For full-sib design:
    σ²_B = (1/2) × V_A + (1/4) × V_D
    H² ≈ 2 × σ²_B / (σ²_B + σ²_W)  (approximation ignoring V_D)

# Returns
Named tuple with variance components and heritability estimate
"""
function estimate_heritability_anova(phenotypes::Vector{Vector{Float64}};
                                      design::Symbol=:half_sib)
    n_families = length(phenotypes)
    
    if n_families < 2
        error("Need at least 2 families for ANOVA")
    end
    
    # Calculate family sizes and means
    family_sizes = [length(fam) for fam in phenotypes]
    family_means = [mean(fam) for fam in phenotypes]
    n_total = sum(family_sizes)
    grand_mean = sum(sum.(phenotypes)) / n_total
    
    # Sum of squares
    ss_between = sum(n .* (m - grand_mean)^2 for (n, m) in zip(family_sizes, family_means))
    ss_within = sum(sum((y - m)^2 for y in fam) for (fam, m) in zip(phenotypes, family_means))
    
    # Degrees of freedom
    df_between = n_families - 1
    df_within = n_total - n_families
    
    # Mean squares
    ms_between = ss_between / df_between
    ms_within = ss_within / df_within
    
    # For unbalanced data, calculate k0
    if all(n == family_sizes[1] for n in family_sizes)
        k0 = Float64(family_sizes[1])
    else
        k0 = (n_total - sum(n^2 for n in family_sizes) / n_total) / df_between
    end
    
    # Variance components
    sigma2_within = ms_within
    sigma2_between = (ms_between - ms_within) / k0
    sigma2_between = max(0.0, sigma2_between)  # Ensure non-negative
    
    sigma2_total = sigma2_between + sigma2_within
    
    # Calculate heritability based on design
    if design == :half_sib
        # σ²_B = (1/4) V_A, so V_A = 4 σ²_B
        Va = 4.0 * sigma2_between
        h2 = Va / sigma2_total
    elseif design == :full_sib
        # σ²_B ≈ (1/2) V_A (ignoring V_D), so V_A ≈ 2 σ²_B
        Va = 2.0 * sigma2_between
        h2 = Va / sigma2_total
    else
        error("Unknown design: $design")
    end
    
    # Clamp to valid range
    h2 = clamp(h2, 0.0, 1.0)
    
    # F-statistic and p-value
    F_stat = ms_between / ms_within
    
    return (heritability=h2, 
            sigma2_between=sigma2_between, 
            sigma2_within=sigma2_within,
            sigma2_total=sigma2_total,
            F_statistic=F_stat,
            df_between=df_between,
            df_within=df_within,
            n_families=n_families,
            n_total=n_total)
end

# =============================================================================
# Section 1.5.3: Maximum Likelihood Estimation
# =============================================================================

"""
    estimate_heritability_ml(phenotypes::Vector{Vector{Float64}};
                              max_iter::Int=100, tol::Float64=1e-6)

Estimate heritability using Restricted Maximum Likelihood (REML).

# Mathematical Background
REML maximizes the likelihood of the data while accounting for the
estimation of fixed effects. For a simple model:

y = Xβ + Zu + e

where:
- X is the design matrix for fixed effects
- Z relates observations to random genetic effects u
- u ~ N(0, Aσ²_g) where A is the relationship matrix
- e ~ N(0, Iσ²_e)

Heritability: h² = σ²_g / (σ²_g + σ²_e)

# Returns
Named tuple with REML estimates
"""
function estimate_heritability_ml(phenotypes::Vector{Vector{Float64}};
                                   max_iter::Int=100, tol::Float64=1e-6)
    # Flatten data and create design matrices
    y = vcat(phenotypes...)
    n = length(y)
    n_families = length(phenotypes)
    
    # Create Z matrix (family indicator)
    Z = zeros(n, n_families)
    idx = 1
    for (i, fam) in enumerate(phenotypes)
        for _ in fam
            Z[idx, i] = 1.0
            idx += 1
        end
    end
    
    # Initialize variance components using ANOVA
    anova_result = estimate_heritability_anova(phenotypes)
    sigma2_g = max(anova_result.sigma2_between, 0.001)
    sigma2_e = max(anova_result.sigma2_within, 0.001)
    
    # REML iteration (simplified EM-like algorithm)
    for iter in 1:max_iter
        # Total variance
        sigma2_p = sigma2_g + sigma2_e
        
        # Variance ratio
        lambda = sigma2_e / sigma2_g
        
        # V matrix = ZZ'σ²_g + Iσ²_e
        V = Z * Z' * sigma2_g + I(n) * sigma2_e
        
        # Inverse of V (using Woodbury identity for efficiency)
        try
            V_inv = inv(V)
        catch
            break  # Singular matrix, stop iteration
        end
        
        # REML likelihood components
        y_centered = y .- mean(y)
        
        # Update variance components
        sigma2_g_new = (y_centered' * V_inv * Z * Z' * V_inv * y_centered)[1] / 
                       max(tr(V_inv * Z * Z' * V_inv * Z * Z'), 1e-10)
        sigma2_e_new = (y_centered' * V_inv * V_inv * y_centered)[1] / 
                       max(tr(V_inv * V_inv), 1e-10)
        
        # Ensure positive
        sigma2_g_new = max(sigma2_g_new, 1e-10)
        sigma2_e_new = max(sigma2_e_new, 1e-10)
        
        # Check convergence
        if abs(sigma2_g_new - sigma2_g) < tol && abs(sigma2_e_new - sigma2_e) < tol
            sigma2_g = sigma2_g_new
            sigma2_e = sigma2_e_new
            break
        end
        
        sigma2_g = sigma2_g_new
        sigma2_e = sigma2_e_new
    end
    
    # Calculate heritability
    sigma2_p = sigma2_g + sigma2_e
    h2 = sigma2_g / sigma2_p
    h2 = clamp(h2, 0.0, 1.0)
    
    return (heritability=h2,
            sigma2_genetic=sigma2_g,
            sigma2_environmental=sigma2_e,
            sigma2_phenotypic=sigma2_p)
end

# =============================================================================
# Section 1.5.4: Selection Response
# =============================================================================

"""
    selection_differential(phenotypes::Vector{Float64}, selected::Vector{Bool})

Calculate the selection differential S.

# Mathematical Background
S = mean of selected individuals - mean of population
S = μ_s - μ

# Returns
Selection differential
"""
function selection_differential(phenotypes::Vector{Float64}, selected::Vector{Bool})
    pop_mean = mean(phenotypes)
    selected_mean = mean(phenotypes[selected])
    return selected_mean - pop_mean
end

"""
    selection_response(h2::Float64, S::Float64)

Calculate expected response to selection (Breeder's Equation).

# Mathematical Background
R = h² × S

where:
- R = response to selection (change in population mean)
- h² = narrow-sense heritability
- S = selection differential

This is the fundamental equation of quantitative genetics.

# Returns
Expected response to selection
"""
function selection_response(h2::Float64, S::Float64)
    return h2 * S
end

"""
    realized_heritability(R::Float64, S::Float64)

Calculate realized heritability from observed selection response.

# Mathematical Background
h²_r = R / S

This is estimated after selection has occurred by comparing
the actual response to the selection differential.

# Returns
Realized heritability
"""
function realized_heritability(R::Float64, S::Float64)
    if S ≈ 0.0
        return 0.0
    end
    return R / S
end

"""
    selection_intensity(p::Float64)

Calculate standardized selection intensity i.

# Mathematical Background
For truncation selection at proportion p:
i = z / p

where z is the ordinate of the standard normal curve at the 
truncation point.

For large samples, i ≈ 2.06 for p = 0.05, i ≈ 1.40 for p = 0.10

# Returns
Selection intensity
"""
function selection_intensity(p::Float64)
    if p <= 0.0 || p >= 1.0
        error("Selection proportion must be between 0 and 1")
    end
    
    # Truncation point
    x = quantile(Normal(0, 1), 1 - p)
    
    # Ordinate at truncation point
    z = pdf(Normal(0, 1), x)
    
    # Selection intensity
    i = z / p
    
    return i
end
