# =============================================================================
# QTL Regression Methods Module
# Chapter 10: Interval Mapping with Regression Analysis
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module Regression

using Statistics
using LinearAlgebra
using Distributions

export haley_knott_regression, haley_knott_scan,
       simple_marker_regression, single_marker_analysis,
       calculate_conditional_probabilities

# =============================================================================
# Section 10.1: Conditional Genotype Probabilities
# =============================================================================

"""
    calculate_conditional_probabilities(left_marker::Vector{Int}, 
                                         right_marker::Vector{Int},
                                         r_left::Float64, r_right::Float64;
                                         design::Symbol=:backcross)

Calculate conditional probabilities of QTL genotypes given flanking markers.

# Mathematical Background
For a QTL at position d between markers with recombination fractions r_L and r_R:

For backcross:
P(Qq | M_L, M_R) = f(marker genotypes, r_L, r_R)

The probabilities are derived using Bayes' theorem and the assumption
that crossovers in adjacent intervals are independent.

# Arguments
- `left_marker`, `right_marker`: Genotypes at flanking markers
- `r_left`, `r_right`: Recombination fractions from QTL to each marker
- `design`: :backcross or :f2

# Returns
Matrix of probabilities: n_individuals × n_qtl_genotypes
"""
function calculate_conditional_probabilities(left_marker::Vector{Int}, 
                                              right_marker::Vector{Int},
                                              r_left::Float64, r_right::Float64;
                                              design::Symbol=:backcross)
    n = length(left_marker)
    @assert length(right_marker) == n "Marker vectors must be same length"
    
    if design == :backcross
        # Two QTL genotypes for backcross: QQ (0) and Qq (1)
        probs = zeros(n, 2)
        
        for i in 1:n
            ml, mr = left_marker[i], right_marker[i]
            
            # Skip missing data
            if ml < 0 || mr < 0
                probs[i, :] .= 0.5  # Uninformative
                continue
            end
            
            # Calculate conditional probabilities
            # P(Q | ML, MR) using recombination fractions
            probs[i, :] = bc_conditional_prob(ml, mr, r_left, r_right)
        end
        
        return probs
        
    elseif design == :f2
        # Three QTL genotypes for F2: QQ (0), Qq (1), qq (2)
        probs = zeros(n, 3)
        
        for i in 1:n
            ml, mr = left_marker[i], right_marker[i]
            
            if ml < 0 || mr < 0
                probs[i, :] .= [0.25, 0.5, 0.25]  # Prior probabilities
                continue
            end
            
            probs[i, :] = f2_conditional_prob(ml, mr, r_left, r_right)
        end
        
        return probs
    else
        error("Unknown design: $design")
    end
end

"""
    bc_conditional_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)

Calculate conditional QTL probabilities for backcross.

For backcross markers coded 0/1:
- 0 = homozygote (e.g., AA)
- 1 = heterozygote (e.g., Aa)
"""
function bc_conditional_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)
    # Recombination/non-recombination probabilities
    R_L = r_left
    NR_L = 1.0 - r_left
    R_R = r_right
    NR_R = 1.0 - r_right
    
    # Prior probability of QTL genotype (0.5 each for backcross)
    prior_QQ = 0.5
    prior_Qq = 0.5
    
    # Marker genotype probabilities given QTL genotype
    # P(ML, MR | Q)
    
    if ml == 0 && mr == 0  # Both homozygous
        # QTL = QQ: need no recombination on both sides
        p_markers_given_QQ = NR_L * NR_R
        # QTL = Qq: need recombination on both sides
        p_markers_given_Qq = R_L * R_R
        
    elseif ml == 0 && mr == 1  # Left homo, right het
        p_markers_given_QQ = NR_L * R_R
        p_markers_given_Qq = R_L * NR_R
        
    elseif ml == 1 && mr == 0  # Left het, right homo
        p_markers_given_QQ = R_L * NR_R
        p_markers_given_Qq = NR_L * R_R
        
    elseif ml == 1 && mr == 1  # Both heterozygous
        p_markers_given_QQ = R_L * R_R
        p_markers_given_Qq = NR_L * NR_R
        
    else
        return [0.5, 0.5]  # Invalid/missing
    end
    
    # Bayes' theorem: P(Q | M) ∝ P(M | Q) × P(Q)
    p_QQ = p_markers_given_QQ * prior_QQ
    p_Qq = p_markers_given_Qq * prior_Qq
    
    # Normalize
    total = p_QQ + p_Qq
    if total ≈ 0.0
        return [0.5, 0.5]
    end
    
    return [p_QQ / total, p_Qq / total]
end

"""
    f2_conditional_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)

Calculate conditional QTL probabilities for F2.

For F2 markers coded 0/1/2:
- 0 = AA
- 1 = Aa  
- 2 = aa
"""
function f2_conditional_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)
    # This is more complex for F2 due to 9 marker-QTL genotype combinations
    # Simplified implementation using conditional probability tables
    
    R_L = r_left
    NR_L = 1.0 - r_left
    R_R = r_right
    NR_R = 1.0 - r_right
    
    # Prior frequencies for F2 QTL: 1:2:1
    prior = [0.25, 0.5, 0.25]
    
    # Transition probabilities P(marker | QTL) - simplified
    # Full implementation would use recombination matrices
    
    # Initialize with priors
    probs = copy(prior)
    
    # Adjust based on flanking markers (simplified model)
    # This is an approximation - full model requires complete transition matrices
    
    # Left marker contribution
    if ml == 0  # Marker AA
        probs[1] *= NR_L^2
        probs[2] *= NR_L * R_L
        probs[3] *= R_L^2
    elseif ml == 1  # Marker Aa
        probs[1] *= 2 * NR_L * R_L
        probs[2] *= NR_L^2 + R_L^2
        probs[3] *= 2 * NR_L * R_L
    elseif ml == 2  # Marker aa
        probs[1] *= R_L^2
        probs[2] *= NR_L * R_L
        probs[3] *= NR_L^2
    end
    
    # Right marker contribution
    if mr == 0
        probs[1] *= NR_R^2
        probs[2] *= NR_R * R_R
        probs[3] *= R_R^2
    elseif mr == 1
        probs[1] *= 2 * NR_R * R_R
        probs[2] *= NR_R^2 + R_R^2
        probs[3] *= 2 * NR_R * R_R
    elseif mr == 2
        probs[1] *= R_R^2
        probs[2] *= NR_R * R_R
        probs[3] *= NR_R^2
    end
    
    # Normalize
    total = sum(probs)
    if total ≈ 0.0
        return [0.25, 0.5, 0.25]
    end
    
    return probs ./ total
end

# =============================================================================
# Section 10.2: Haley-Knott Regression
# =============================================================================

"""
    haley_knott_regression(phenotypes::Vector{Float64}, probs::Matrix{Float64};
                            design::Symbol=:backcross)

Perform Haley-Knott regression QTL analysis at a single position.

# Mathematical Background
The Haley-Knott method approximates interval mapping by regressing
phenotypes on conditional genotype probabilities:

y = Xβ + ε

where X contains:
- Intercept (column of 1s)
- Additive effect: p(QQ) - p(qq) for F2, or p(QQ) for BC
- Dominance effect: p(Qq) for F2

The F-statistic tests H₀: no QTL at this position.

# Arguments
- `phenotypes`: Vector of phenotype values
- `probs`: Matrix of conditional QTL genotype probabilities

# Returns
Named tuple with regression results, LOD score, and effect estimates
"""
function haley_knott_regression(phenotypes::Vector{Float64}, probs::Matrix{Float64};
                                 design::Symbol=:backcross)
    n = length(phenotypes)
    n_geno = size(probs, 2)
    
    @assert size(probs, 1) == n "Probability matrix rows must match phenotype length"
    
    # Handle missing phenotypes
    valid_idx = .!isnan.(phenotypes)
    y = phenotypes[valid_idx]
    p = probs[valid_idx, :]
    n_valid = length(y)
    
    if n_valid < 3
        return (lod=0.0, f_stat=0.0, p_value=1.0, effects=zeros(0),
                r_squared=0.0, n=n_valid, converged=false)
    end
    
    if design == :backcross
        # Design matrix: [intercept, additive]
        X = hcat(ones(n_valid), p[:, 1])  # p(QQ)
        
    elseif design == :f2
        # Design matrix: [intercept, additive (p(QQ)-p(qq)), dominance (p(Qq))]
        X_additive = p[:, 1] .- p[:, 3]  # p(QQ) - p(qq)
        X_dominance = p[:, 2]            # p(Qq)
        X = hcat(ones(n_valid), X_additive, X_dominance)
    else
        error("Unknown design: $design")
    end
    
    # Fit regression using least squares
    # β = (X'X)⁻¹X'y
    try
        XtX = X' * X
        Xty = X' * y
        beta = XtX \ Xty
        
        # Predictions and residuals
        y_pred = X * beta
        residuals = y .- y_pred
        
        # Sum of squares
        ss_total = sum((y .- mean(y)).^2)
        ss_residual = sum(residuals.^2)
        ss_regression = ss_total - ss_residual
        
        # R-squared
        r_squared = 1.0 - ss_residual / ss_total
        
        # Degrees of freedom
        df_regression = size(X, 2) - 1  # Exclude intercept
        df_residual = n_valid - size(X, 2)
        
        if df_residual < 1
            return (lod=0.0, f_stat=0.0, p_value=1.0, effects=beta,
                    r_squared=r_squared, n=n_valid, converged=false)
        end
        
        # Mean squares
        ms_regression = ss_regression / df_regression
        ms_residual = ss_residual / df_residual
        
        # F-statistic
        f_stat = ms_regression / ms_residual
        
        # P-value
        p_value = ccdf(FDist(df_regression, df_residual), f_stat)
        
        # LOD score: LOD ≈ n/(2ln10) × ln(1/(1-R²))
        # Or using F-statistic: LOD = (n/2) × log10(1 + F×df1/df2)
        lod = (n_valid / 2.0) * log10(1.0 + f_stat * df_regression / df_residual)
        
        # Effect estimates
        if design == :backcross
            effects = (mu=beta[1], a=beta[2])
        else
            effects = (mu=beta[1], a=beta[2], d=length(beta)>2 ? beta[3] : 0.0)
        end
        
        return (lod=lod, f_stat=f_stat, p_value=p_value, 
                effects=effects, r_squared=r_squared, 
                residual_variance=ms_residual, n=n_valid, converged=true)
        
    catch e
        # Regression failed (singular matrix, etc.)
        return (lod=0.0, f_stat=0.0, p_value=1.0, effects=nothing,
                r_squared=0.0, n=n_valid, converged=false, error=string(e))
    end
end

"""
    haley_knott_scan(phenotypes::Vector{Float64}, 
                      genotypes::Matrix{Int},
                      map_positions::Vector{Float64};
                      design::Symbol=:backcross,
                      step::Float64=1.0)

Perform genome-wide QTL scan using Haley-Knott regression.

# Arguments
- `phenotypes`: Vector of phenotype values
- `genotypes`: Matrix of marker genotypes (individuals × markers)
- `map_positions`: Cumulative map positions (cM) for each marker
- `step`: Step size (cM) for scanning between markers

# Returns
Named tuple with LOD profile and peak information
"""
function haley_knott_scan(phenotypes::Vector{Float64}, 
                           genotypes::Matrix{Int},
                           map_positions::Vector{Float64};
                           design::Symbol=:backcross,
                           step::Float64=1.0,
                           map_function::Symbol=:haldane)
    n_ind, n_markers = size(genotypes)
    
    @assert length(phenotypes) == n_ind "Phenotype length must match individuals"
    @assert length(map_positions) == n_markers "Map positions must match markers"
    
    # Results storage
    scan_positions = Float64[]
    scan_lod = Float64[]
    scan_effects = []
    
    # Scan each interval
    for j in 1:(n_markers-1)
        pos_left = map_positions[j]
        pos_right = map_positions[j+1]
        interval_length = pos_right - pos_left
        
        # Generate positions within interval
        n_steps = max(1, Int(ceil(interval_length / step)))
        positions = range(pos_left, pos_right, length=n_steps+1)
        
        for pos in positions
            # Calculate recombination fractions
            d_left = pos - pos_left
            d_right = pos_right - pos
            
            if map_function == :haldane
                r_left = 0.5 * (1.0 - exp(-2.0 * d_left / 100.0))
                r_right = 0.5 * (1.0 - exp(-2.0 * d_right / 100.0))
            else  # Kosambi
                r_left = 0.5 * tanh(2.0 * d_left / 100.0)
                r_right = 0.5 * tanh(2.0 * d_right / 100.0)
            end
            
            # Calculate conditional probabilities
            probs = calculate_conditional_probabilities(
                genotypes[:, j], genotypes[:, j+1],
                r_left, r_right, design=design
            )
            
            # Run regression
            result = haley_knott_regression(phenotypes, probs, design=design)
            
            push!(scan_positions, pos)
            push!(scan_lod, result.lod)
            push!(scan_effects, result.effects)
        end
    end
    
    # Find peaks
    max_lod, max_idx = findmax(scan_lod)
    
    return (positions=scan_positions, 
            lod=scan_lod, 
            effects=scan_effects,
            max_lod=max_lod, 
            max_position=scan_positions[max_idx],
            max_effects=scan_effects[max_idx])
end

# =============================================================================
# Section 10.3: Single Marker Analysis
# =============================================================================

"""
    single_marker_analysis(phenotypes::Vector{Float64}, genotypes::Vector{Int};
                            design::Symbol=:backcross)

Perform single marker QTL analysis using ANOVA/regression.

# Mathematical Background
Tests for association between marker genotype and phenotype using:
1. ANOVA F-test for differences among genotype classes
2. Linear regression on genetic indicators

This is simpler but less powerful than interval mapping because:
- QTL effects are confounded with recombination
- Only tests at marker positions

# Returns
Named tuple with test statistics and effect estimates
"""
function single_marker_analysis(phenotypes::Vector{Float64}, genotypes::Vector{Int};
                                 design::Symbol=:backcross)
    # Remove missing data
    valid_idx = (genotypes .>= 0) .& .!isnan.(phenotypes)
    y = phenotypes[valid_idx]
    g = genotypes[valid_idx]
    n = length(y)
    
    if n < 3
        return (f_stat=0.0, p_value=1.0, lod=0.0, n=n)
    end
    
    # Calculate group means
    if design == :backcross
        classes = [0, 1]
    else  # F2
        classes = [0, 1, 2]
    end
    
    group_means = Dict{Int, Float64}()
    group_counts = Dict{Int, Int}()
    
    for c in classes
        idx = g .== c
        if any(idx)
            group_means[c] = mean(y[idx])
            group_counts[c] = sum(idx)
        end
    end
    
    n_groups = length(group_means)
    
    if n_groups < 2
        return (f_stat=0.0, p_value=1.0, lod=0.0, n=n)
    end
    
    # ANOVA calculations
    grand_mean = mean(y)
    
    # SS between groups
    ss_between = sum(count * (m - grand_mean)^2 
                     for (c, m) in group_means for count in [group_counts[c]])
    
    # SS within groups
    ss_within = sum((y[i] - group_means[g[i]])^2 for i in 1:n)
    
    # Degrees of freedom
    df_between = n_groups - 1
    df_within = n - n_groups
    
    if df_within < 1
        return (f_stat=0.0, p_value=1.0, lod=0.0, n=n)
    end
    
    # Mean squares
    ms_between = ss_between / df_between
    ms_within = ss_within / df_within
    
    # F-statistic
    f_stat = ms_between / ms_within
    
    # P-value
    p_value = ccdf(FDist(df_between, df_within), f_stat)
    
    # LOD score
    ss_total = ss_between + ss_within
    r_squared = ss_between / ss_total
    lod = (n / 2.0) * log10(1.0 / (1.0 - r_squared))
    
    # Effect estimates
    if design == :backcross && length(group_means) == 2
        a = (get(group_means, 0, 0.0) - get(group_means, 1, 0.0)) / 2.0
        effects = (a=a,)
    elseif design == :f2 && length(group_means) == 3
        a = (get(group_means, 0, 0.0) - get(group_means, 2, 0.0)) / 2.0
        d = get(group_means, 1, 0.0) - (get(group_means, 0, 0.0) + get(group_means, 2, 0.0)) / 2.0
        effects = (a=a, d=d)
    else
        effects = nothing
    end
    
    return (f_stat=f_stat, p_value=p_value, lod=lod, 
            r_squared=r_squared, effects=effects,
            group_means=group_means, group_counts=group_counts, n=n)
end

"""
    simple_marker_regression(phenotypes::Vector{Float64}, genotypes::Vector{Int})

Simple linear regression of phenotype on marker genotype.

# Returns
Named tuple with regression coefficients and statistics
"""
function simple_marker_regression(phenotypes::Vector{Float64}, genotypes::Vector{Int})
    # Remove missing
    valid_idx = (genotypes .>= 0) .& .!isnan.(phenotypes)
    y = phenotypes[valid_idx]
    x = Float64.(genotypes[valid_idx])
    n = length(y)
    
    if n < 3
        return (slope=0.0, intercept=0.0, r_squared=0.0, p_value=1.0)
    end
    
    # Simple linear regression
    x_mean = mean(x)
    y_mean = mean(y)
    
    cov_xy = sum((x .- x_mean) .* (y .- y_mean))
    var_x = sum((x .- x_mean).^2)
    
    if var_x ≈ 0.0
        return (slope=0.0, intercept=y_mean, r_squared=0.0, p_value=1.0)
    end
    
    slope = cov_xy / var_x
    intercept = y_mean - slope * x_mean
    
    # R-squared
    y_pred = slope .* x .+ intercept
    ss_total = sum((y .- y_mean).^2)
    ss_residual = sum((y .- y_pred).^2)
    r_squared = 1.0 - ss_residual / ss_total
    
    # t-test for slope
    se_slope = sqrt(ss_residual / (n - 2) / var_x)
    t_stat = slope / se_slope
    p_value = 2.0 * ccdf(TDist(n - 2), abs(t_stat))
    
    return (slope=slope, intercept=intercept, r_squared=r_squared, 
            se_slope=se_slope, t_stat=t_stat, p_value=p_value, n=n)
end

end # module Regression
