# =============================================================================
# Threshold and Precision Analysis Module
# Chapter 12: Threshold and Precision Analysis
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module ThresholdPrecision

using Statistics
using Random
using Distributions

export permutation_threshold, bootstrap_qtl_position, 
       bootstrap_qtl_effect, power_analysis,
       lod_drop_interval

# =============================================================================
# Section 12.1: Permutation Testing
# =============================================================================

"""
    permutation_threshold(phenotypes::Vector{Float64},
                           genotypes::Matrix{Int},
                           map_positions::Vector{Float64},
                           scan_function::Function;
                           n_perm::Int=1000,
                           alpha::Float64=0.05,
                           design::Symbol=:backcross)

Calculate significance threshold using permutation testing.

# Mathematical Background
Permutation tests shuffle phenotypes while keeping genotypes fixed.
This breaks any true QTL-phenotype association while maintaining
the genome structure and multiple testing burden.

The empirical genome-wide threshold is the (1-α) quantile of
maximum LOD scores from permuted datasets.

# Arguments
- `scan_function`: Function that performs QTL scan and returns max LOD
- `n_perm`: Number of permutations
- `alpha`: Significance level

# Returns
Named tuple with thresholds at various significance levels
"""
function permutation_threshold(phenotypes::Vector{Float64},
                                genotypes::Matrix{Int},
                                map_positions::Vector{Float64},
                                scan_function::Function;
                                n_perm::Int=1000,
                                alpha::Float64=0.05,
                                design::Symbol=:backcross,
                                seed::Int=42)
    Random.seed!(seed)
    
    max_lods = Float64[]
    valid_idx = .!isnan.(phenotypes)
    
    for perm in 1:n_perm
        # Shuffle phenotypes
        perm_pheno = copy(phenotypes)
        perm_pheno[valid_idx] = shuffle(phenotypes[valid_idx])
        
        # Run scan with permuted data
        try
            result = scan_function(perm_pheno, genotypes, map_positions, design=design)
            push!(max_lods, result.max_lod)
        catch
            push!(max_lods, 0.0)
        end
    end
    
    # Sort for quantile calculation
    sort!(max_lods)
    
    # Calculate thresholds at various levels
    function get_threshold(alpha)
        idx = Int(ceil((1 - alpha) * n_perm))
        return max_lods[min(idx, n_perm)]
    end
    
    return (threshold_05 = get_threshold(0.05),
            threshold_01 = get_threshold(0.01),
            threshold_001 = get_threshold(0.001),
            threshold_custom = get_threshold(alpha),
            alpha = alpha,
            n_permutations = n_perm,
            max_lod_distribution = max_lods)
end

"""
    chromosome_permutation_threshold(phenotypes::Vector{Float64},
                                      genotypes::Matrix{Int},
                                      map_positions::Vector{Float64},
                                      chromosome_idx::Vector{Vector{Int}};
                                      n_perm::Int=1000,
                                      alpha::Float64=0.05)

Calculate chromosome-wide significance thresholds.

# Mathematical Background
Less stringent than genome-wide threshold.
Accounts for multiple testing within a single chromosome only.

# Returns
Vector of thresholds for each chromosome
"""
function chromosome_permutation_threshold(phenotypes::Vector{Float64},
                                           genotypes::Matrix{Int},
                                           map_positions::Vector{Float64},
                                           chromosome_markers::Vector{Vector{Int}};
                                           n_perm::Int=1000,
                                           alpha::Float64=0.05)
    n_chrom = length(chromosome_markers)
    thresholds = zeros(n_chrom)
    
    valid_idx = .!isnan.(phenotypes)
    
    for (chr_idx, markers) in enumerate(chromosome_markers)
        chr_geno = genotypes[:, markers]
        chr_pos = map_positions[markers]
        
        max_lods = Float64[]
        
        for _ in 1:n_perm
            perm_pheno = copy(phenotypes)
            perm_pheno[valid_idx] = shuffle(phenotypes[valid_idx])
            
            # Simple scan for this chromosome
            max_lod = 0.0
            # Scan implementation would go here
            
            push!(max_lods, max_lod)
        end
        
        sort!(max_lods)
        idx = Int(ceil((1 - alpha) * n_perm))
        thresholds[chr_idx] = max_lods[min(idx, n_perm)]
    end
    
    return thresholds
end

# =============================================================================
# Section 12.2: Bootstrap Analysis
# =============================================================================

"""
    bootstrap_qtl_position(phenotypes::Vector{Float64},
                            genotypes::Matrix{Int},
                            map_positions::Vector{Float64},
                            scan_function::Function;
                            n_boot::Int=1000,
                            design::Symbol=:backcross)

Bootstrap confidence interval for QTL position.

# Mathematical Background
Non-parametric bootstrap resamples individuals with replacement.
The distribution of peak positions across bootstrap samples
provides a confidence interval for QTL location.

# Returns
Named tuple with bootstrap distribution and CI
"""
function bootstrap_qtl_position(phenotypes::Vector{Float64},
                                 genotypes::Matrix{Int},
                                 map_positions::Vector{Float64},
                                 scan_function::Function;
                                 n_boot::Int=1000,
                                 design::Symbol=:backcross,
                                 seed::Int=42)
    Random.seed!(seed)
    
    n_ind = length(phenotypes)
    peak_positions = Float64[]
    peak_lods = Float64[]
    
    for _ in 1:n_boot
        # Resample individuals with replacement
        idx = rand(1:n_ind, n_ind)
        
        boot_pheno = phenotypes[idx]
        boot_geno = genotypes[idx, :]
        
        # Run scan
        try
            result = scan_function(boot_pheno, boot_geno, map_positions, design=design)
            push!(peak_positions, result.max_position)
            push!(peak_lods, result.max_lod)
        catch
            continue
        end
    end
    
    if isempty(peak_positions)
        return (estimate=NaN, ci_lower=NaN, ci_upper=NaN, n_valid=0)
    end
    
    # Calculate confidence intervals
    sort!(peak_positions)
    n = length(peak_positions)
    
    ci_lower = peak_positions[max(1, Int(floor(0.025 * n)))]
    ci_upper = peak_positions[min(n, Int(ceil(0.975 * n)))]
    
    return (estimate = median(peak_positions),
            ci_lower = ci_lower,
            ci_upper = ci_upper,
            mean = mean(peak_positions),
            std = std(peak_positions),
            n_valid = n,
            distribution = peak_positions)
end

"""
    bootstrap_qtl_effect(phenotypes::Vector{Float64},
                          genotypes::Matrix{Int},
                          map_positions::Vector{Float64},
                          scan_function::Function;
                          n_boot::Int=1000)

Bootstrap confidence interval for QTL effect size.

# Returns
Named tuple with effect estimate and CI
"""
function bootstrap_qtl_effect(phenotypes::Vector{Float64},
                               genotypes::Matrix{Int},
                               map_positions::Vector{Float64},
                               scan_function::Function;
                               n_boot::Int=1000,
                               design::Symbol=:backcross)
    n_ind = length(phenotypes)
    effects = Float64[]
    
    for _ in 1:n_boot
        idx = rand(1:n_ind, n_ind)
        
        boot_pheno = phenotypes[idx]
        boot_geno = genotypes[idx, :]
        
        try
            result = scan_function(boot_pheno, boot_geno, map_positions, design=design)
            if haskey(result, :max_effects) && result.max_effects !== nothing
                if design == :backcross
                    push!(effects, result.max_effects.a)
                elseif design == :f2
                    push!(effects, result.max_effects.a)  # Additive effect
                end
            end
        catch
            continue
        end
    end
    
    if isempty(effects)
        return (estimate=NaN, ci_lower=NaN, ci_upper=NaN, n_valid=0)
    end
    
    sort!(effects)
    n = length(effects)
    
    ci_lower = effects[max(1, Int(floor(0.025 * n)))]
    ci_upper = effects[min(n, Int(ceil(0.975 * n)))]
    
    return (estimate = median(effects),
            ci_lower = ci_lower,
            ci_upper = ci_upper,
            mean = mean(effects),
            std = std(effects),
            n_valid = n)
end

"""
    lod_drop_interval(positions::Vector{Float64}, lod::Vector{Float64};
                       drop::Float64=1.5)

Calculate LOD drop confidence interval.

# Mathematical Background
The x-LOD support interval contains all positions where:
LOD > max(LOD) - x

Common choices:
- 1-LOD: ~ 85% confidence
- 1.5-LOD: ~ 95% confidence  
- 2-LOD: ~ 99% confidence

# Returns
Named tuple with interval boundaries
"""
function lod_drop_interval(positions::Vector{Float64}, lod::Vector{Float64};
                            drop::Float64=1.5)
    max_lod, max_idx = findmax(lod)
    threshold = max_lod - drop
    
    # Find left boundary
    left_idx = 1
    for i in max_idx:-1:1
        if lod[i] >= threshold
            left_idx = i
        end
    end
    
    # Find right boundary
    right_idx = length(lod)
    for i in max_idx:length(lod)
        if lod[i] >= threshold
            right_idx = i
        end
    end
    
    return (peak_position = positions[max_idx],
            peak_lod = max_lod,
            left_boundary = positions[left_idx],
            right_boundary = positions[right_idx],
            interval_width = positions[right_idx] - positions[left_idx],
            lod_drop = drop)
end

# =============================================================================
# Section 12.3: Power Analysis
# =============================================================================

"""
    power_analysis(n::Int, h2_qtl::Float64, alpha::Float64;
                    design::Symbol=:backcross,
                    lod_threshold::Float64=3.0)

Calculate statistical power to detect a QTL.

# Mathematical Background
Power depends on:
1. Sample size (n)
2. QTL heritability (h²_QTL = σ²_QTL / σ²_P)
3. Significance threshold (α)
4. Marker density

Approximate power formula (Otto & Jones, 2000):
Power ≈ 1 - Φ(z_α - √(n × h²/(1-h²)))

where Φ is the standard normal CDF.

# Returns
Named tuple with power estimate and related statistics
"""
function power_analysis(n::Int, h2_qtl::Float64, alpha::Float64;
                         design::Symbol=:backcross,
                         lod_threshold::Float64=3.0)
    if h2_qtl <= 0.0 || h2_qtl >= 1.0
        error("QTL heritability must be between 0 and 1")
    end
    
    # Convert LOD threshold to z-score (approximately)
    # LOD ≈ z²/(2ln10) for large samples
    z_alpha = sqrt(2 * log(10) * lod_threshold)
    
    # Non-centrality parameter
    if design == :backcross
        # For backcross: 2 genotype classes
        lambda = sqrt(n * h2_qtl / (1 - h2_qtl))
    elseif design == :f2
        # For F2: slightly different due to 3 genotype classes
        lambda = sqrt(n * h2_qtl / (1 - h2_qtl)) * sqrt(0.5)
    else
        lambda = sqrt(n * h2_qtl / (1 - h2_qtl))
    end
    
    # Power calculation using normal approximation
    power = 1.0 - cdf(Normal(), z_alpha - lambda)
    
    # Sample size for desired power
    function sample_size_for_power(target_power::Float64)
        z_beta = quantile(Normal(), 1 - target_power)
        n_required = ceil((z_alpha - z_beta)^2 * (1 - h2_qtl) / h2_qtl)
        return Int(n_required)
    end
    
    return (power = power,
            sample_size = n,
            h2_qtl = h2_qtl,
            alpha = alpha,
            lod_threshold = lod_threshold,
            z_alpha = z_alpha,
            noncentrality = lambda,
            n_for_80_power = sample_size_for_power(0.80),
            n_for_90_power = sample_size_for_power(0.90))
end

"""
    minimum_sample_size(h2_qtl::Float64, target_power::Float64, alpha::Float64;
                         design::Symbol=:backcross)

Calculate minimum sample size for desired power.

# Returns
Required sample size
"""
function minimum_sample_size(h2_qtl::Float64, target_power::Float64, alpha::Float64;
                              design::Symbol=:backcross,
                              lod_threshold::Float64=3.0)
    z_alpha = sqrt(2 * log(10) * lod_threshold)
    z_beta = quantile(Normal(), target_power)
    
    n = (z_alpha + z_beta)^2 * (1 - h2_qtl) / h2_qtl
    
    if design == :f2
        n *= 2  # F2 needs larger sample
    end
    
    return Int(ceil(n))
end

"""
    effect_size_precision(n::Int, sigma2::Float64, design::Symbol=:backcross)

Calculate expected precision of QTL effect estimates.

# Mathematical Background
Standard error of additive effect estimate:
SE(a) ≈ σ / √(n/2) for backcross
SE(a) ≈ σ / √(n/4) for F2

# Returns
Named tuple with expected SE
"""
function effect_size_precision(n::Int, sigma2::Float64; design::Symbol=:backcross)
    sigma = sqrt(sigma2)
    
    if design == :backcross
        se_a = sigma / sqrt(n / 2)
    elseif design == :f2
        se_a = sigma / sqrt(n / 4)
        se_d = sigma / sqrt(n / 2)
        return (se_additive = se_a, se_dominance = se_d, n = n, sigma = sigma)
    else
        se_a = sigma / sqrt(n / 2)
    end
    
    # 95% CI half-width
    ci_halfwidth = 1.96 * se_a
    
    return (se_additive = se_a,
            ci_halfwidth_95 = ci_halfwidth,
            n = n,
            sigma = sigma)
end

end # module ThresholdPrecision
