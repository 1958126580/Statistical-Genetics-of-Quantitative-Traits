# =============================================================================
# QTL Maximum Likelihood Methods Module
# Chapter 11: Interval Mapping by Maximum Likelihood Approach
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module MLE

using Statistics
using LinearAlgebra
using Distributions

export interval_mapping_em, em_qtl_backcross, em_qtl_f2,
       lod_score, lod_profile, lod_support_interval

# =============================================================================
# Section 11.1: The Mixture Model for QTL Mapping
# =============================================================================

"""
    mixture_density(y::Float64, probs::Vector{Float64}, 
                    means::Vector{Float64}, sigma::Float64)

Calculate mixture density for a single observation.

# Mathematical Background
For QTL interval mapping, the phenotype distribution is a mixture:

f(y) = Σⱼ πⱼ × φ(y; μⱼ, σ²)

where:
- πⱼ = P(QTL genotype j | marker data) (conditional probability)
- φ(y; μⱼ, σ²) = normal density with mean μⱼ and variance σ²

# Returns
Mixture density value
"""
function mixture_density(y::Float64, probs::Vector{Float64}, 
                          means::Vector{Float64}, sigma::Float64)
    if sigma <= 0.0
        error("Variance must be positive")
    end
    
    density = 0.0
    for j in 1:length(probs)
        # Normal density for component j
        component_density = pdf(Normal(means[j], sigma), y)
        density += probs[j] * component_density
    end
    
    return density
end

"""
    mixture_log_likelihood(phenotypes::Vector{Float64}, 
                            probs::Matrix{Float64},
                            means::Vector{Float64}, sigma::Float64)

Calculate log-likelihood for QTL mixture model.

# Mathematical Background
L(θ) = Σᵢ log[f(yᵢ | θ)]
     = Σᵢ log[Σⱼ πᵢⱼ × φ(yᵢ; μⱼ, σ²)]

# Returns
Log-likelihood value
"""
function mixture_log_likelihood(phenotypes::Vector{Float64}, 
                                 probs::Matrix{Float64},
                                 means::Vector{Float64}, sigma::Float64)
    n = length(phenotypes)
    log_lik = 0.0
    
    for i in 1:n
        if isnan(phenotypes[i])
            continue
        end
        
        density = mixture_density(phenotypes[i], probs[i, :], means, sigma)
        
        if density <= 0.0
            log_lik += -1e10  # Penalty for impossible data
        else
            log_lik += log(density)
        end
    end
    
    return log_lik
end

# =============================================================================
# Section 11.2: EM Algorithm for QTL Mapping
# =============================================================================

"""
    em_qtl_backcross(phenotypes::Vector{Float64}, probs::Matrix{Float64};
                      max_iter::Int=100, tol::Float64=1e-6)

EM algorithm for QTL mapping in backcross population.

# Mathematical Background
For backcross, there are 2 QTL genotype classes (QQ and Qq).

E-step: Calculate posterior probabilities
    wᵢⱼ = πᵢⱼ × φ(yᵢ; μⱼ, σ²) / Σₖ πᵢₖ × φ(yᵢ; μₖ, σ²)

M-step: Update parameters
    μⱼ = Σᵢ wᵢⱼ × yᵢ / Σᵢ wᵢⱼ
    σ² = Σᵢ Σⱼ wᵢⱼ × (yᵢ - μⱼ)² / n

# Arguments
- `phenotypes`: Vector of phenotype values
- `probs`: Matrix of conditional QTL genotype probabilities (n × 2)

# Returns
Named tuple with estimated parameters, log-likelihood, and convergence info
"""
function em_qtl_backcross(phenotypes::Vector{Float64}, probs::Matrix{Float64};
                           max_iter::Int=100, tol::Float64=1e-6)
    n = length(phenotypes)
    
    # Remove missing values for calculations
    valid_idx = .!isnan.(phenotypes)
    y = phenotypes[valid_idx]
    p = probs[valid_idx, :]
    n_valid = sum(valid_idx)
    
    if n_valid < 3
        return (mu=zeros(2), sigma=0.0, log_lik=-Inf, 
                converged=false, n_iter=0, error="Insufficient data")
    end
    
    # Initialize parameters
    # Start with phenotype-based initial guesses
    y_sorted = sort(y)
    mu = [mean(y_sorted[1:div(n_valid,2)]), mean(y_sorted[div(n_valid,2)+1:end])]
    sigma = std(y)
    
    if sigma ≈ 0.0
        sigma = 1.0
    end
    
    log_lik_old = -Inf
    
    # EM iterations
    for iter in 1:max_iter
        # E-step: Calculate posterior probabilities (responsibilities)
        w = zeros(n_valid, 2)
        
        for i in 1:n_valid
            for j in 1:2
                w[i, j] = p[i, j] * pdf(Normal(mu[j], sigma), y[i])
            end
            
            # Normalize
            w_sum = sum(w[i, :])
            if w_sum > 0
                w[i, :] ./= w_sum
            else
                w[i, :] .= 0.5  # Uniform if density is 0
            end
        end
        
        # M-step: Update parameters
        n_eff = sum(w, dims=1)  # Effective sample sizes
        
        # Update means
        for j in 1:2
            if n_eff[j] > 0
                mu[j] = sum(w[:, j] .* y) / n_eff[j]
            end
        end
        
        # Update variance
        sigma2_new = 0.0
        for i in 1:n_valid
            for j in 1:2
                sigma2_new += w[i, j] * (y[i] - mu[j])^2
            end
        end
        sigma2_new /= n_valid
        sigma = sqrt(max(sigma2_new, 1e-10))
        
        # Calculate log-likelihood
        log_lik = mixture_log_likelihood(y, p, mu, sigma)
        
        # Check convergence
        if abs(log_lik - log_lik_old) < tol
            return (mu=mu, sigma=sigma, log_lik=log_lik,
                    converged=true, n_iter=iter, weights=w)
        end
        
        log_lik_old = log_lik
    end
    
    # Did not converge
    log_lik = mixture_log_likelihood(y, p, mu, sigma)
    return (mu=mu, sigma=sigma, log_lik=log_lik,
            converged=false, n_iter=max_iter, weights=nothing)
end

"""
    em_qtl_f2(phenotypes::Vector{Float64}, probs::Matrix{Float64};
               max_iter::Int=100, tol::Float64=1e-6)

EM algorithm for QTL mapping in F2 population.

# Mathematical Background
For F2, there are 3 QTL genotype classes (QQ, Qq, qq).

The model uses:
- μ_QQ = μ + a
- μ_Qq = μ + d  
- μ_qq = μ - a

where μ is the midpoint, a is the additive effect, d is dominance.

# Returns
Named tuple with estimated parameters including additive/dominance effects
"""
function em_qtl_f2(phenotypes::Vector{Float64}, probs::Matrix{Float64};
                    max_iter::Int=100, tol::Float64=1e-6)
    n = length(phenotypes)
    
    # Remove missing values
    valid_idx = .!isnan.(phenotypes)
    y = phenotypes[valid_idx]
    p = probs[valid_idx, :]
    n_valid = sum(valid_idx)
    
    if n_valid < 4
        return (mu=0.0, a=0.0, d=0.0, sigma=0.0, log_lik=-Inf,
                converged=false, n_iter=0)
    end
    
    # Initialize parameters
    y_mean = mean(y)
    y_std = std(y)
    
    mu = y_mean
    a = 0.1 * y_std  # Small initial additive effect
    d = 0.0          # No dominance initially
    sigma = y_std / 2.0
    
    if sigma ≈ 0.0
        sigma = 1.0
    end
    
    log_lik_old = -Inf
    
    # EM iterations
    for iter in 1:max_iter
        # Current genotype means
        means = [mu + a, mu + d, mu - a]  # QQ, Qq, qq
        
        # E-step: Calculate responsibilities
        w = zeros(n_valid, 3)
        
        for i in 1:n_valid
            for j in 1:3
                w[i, j] = p[i, j] * pdf(Normal(means[j], sigma), y[i])
            end
            
            w_sum = sum(w[i, :])
            if w_sum > 0
                w[i, :] ./= w_sum
            else
                w[i, :] .= [0.25, 0.5, 0.25]
            end
        end
        
        # M-step: Update parameters
        n_eff = vec(sum(w, dims=1))
        
        # Weighted means for each genotype class
        mu_QQ = n_eff[1] > 0 ? sum(w[:, 1] .* y) / n_eff[1] : mu + a
        mu_Qq = n_eff[2] > 0 ? sum(w[:, 2] .* y) / n_eff[2] : mu + d
        mu_qq = n_eff[3] > 0 ? sum(w[:, 3] .* y) / n_eff[3] : mu - a
        
        # Estimate mu, a, d from genotype means
        mu = (mu_QQ + mu_qq) / 2.0
        a = (mu_QQ - mu_qq) / 2.0
        d = mu_Qq - mu
        
        # Update variance
        sigma2_new = 0.0
        new_means = [mu + a, mu + d, mu - a]
        
        for i in 1:n_valid
            for j in 1:3
                sigma2_new += w[i, j] * (y[i] - new_means[j])^2
            end
        end
        sigma2_new /= n_valid
        sigma = sqrt(max(sigma2_new, 1e-10))
        
        # Calculate log-likelihood
        log_lik = mixture_log_likelihood(y, p, new_means, sigma)
        
        # Check convergence
        if abs(log_lik - log_lik_old) < tol
            return (mu=mu, a=a, d=d, sigma=sigma, log_lik=log_lik,
                    genotype_means=new_means, converged=true, n_iter=iter)
        end
        
        log_lik_old = log_lik
    end
    
    # Did not converge
    new_means = [mu + a, mu + d, mu - a]
    log_lik = mixture_log_likelihood(y, p, new_means, sigma)
    
    return (mu=mu, a=a, d=d, sigma=sigma, log_lik=log_lik,
            genotype_means=new_means, converged=false, n_iter=max_iter)
end

# =============================================================================
# Section 11.3: LOD Score Calculation
# =============================================================================

"""
    lod_score(log_lik_qtl::Float64, log_lik_null::Float64)

Calculate LOD score from log-likelihoods.

# Mathematical Background
LOD = log₁₀(L_QTL / L_null)
    = (log_lik_qtl - log_lik_null) / ln(10)

LOD = 3 corresponds to odds of ~1000:1 in favor of QTL.

# Returns
LOD score
"""
function lod_score(log_lik_qtl::Float64, log_lik_null::Float64)
    return (log_lik_qtl - log_lik_null) / log(10.0)
end

"""
    null_model_log_likelihood(phenotypes::Vector{Float64})

Calculate log-likelihood under null hypothesis (no QTL).

# Mathematical Background
Under H₀, all observations come from a single normal distribution:
L₀ = Πᵢ φ(yᵢ; μ̂, σ̂²)

where μ̂ = mean(y) and σ̂² = var(y).
"""
function null_model_log_likelihood(phenotypes::Vector{Float64})
    valid = filter(!isnan, phenotypes)
    n = length(valid)
    
    if n < 2
        return -Inf
    end
    
    mu = mean(valid)
    sigma = std(valid)
    
    if sigma ≈ 0.0
        return -Inf
    end
    
    log_lik = sum(logpdf(Normal(mu, sigma), y) for y in valid)
    return log_lik
end

"""
    interval_mapping_em(phenotypes::Vector{Float64},
                         genotypes::Matrix{Int},
                         map_positions::Vector{Float64};
                         design::Symbol=:backcross,
                         step::Float64=1.0,
                         max_iter::Int=100)

Full interval mapping using EM algorithm.

# Arguments
- `phenotypes`: Phenotype vector
- `genotypes`: Marker genotype matrix (individuals × markers)
- `map_positions`: Cumulative map positions (cM)
- `design`: :backcross or :f2
- `step`: Scanning step size (cM)

# Returns
Named tuple with complete scan results
"""
function interval_mapping_em(phenotypes::Vector{Float64},
                              genotypes::Matrix{Int},
                              map_positions::Vector{Float64};
                              design::Symbol=:backcross,
                              step::Float64=1.0,
                              max_iter::Int=100)
    n_ind, n_markers = size(genotypes)
    
    # Calculate null model log-likelihood
    log_lik_null = null_model_log_likelihood(phenotypes)
    
    # Results storage
    positions = Float64[]
    lod_values = Float64[]
    effects = []
    log_liks = Float64[]
    
    # Import conditional probability function
    # (In practice, this would be imported from Regression module)
    
    # Scan each interval
    for j in 1:(n_markers-1)
        pos_left = map_positions[j]
        pos_right = map_positions[j+1]
        interval_length = pos_right - pos_left
        
        if interval_length <= 0
            continue
        end
        
        # Positions within interval
        n_steps = max(1, Int(ceil(interval_length / step)))
        interval_positions = range(pos_left, pos_right, length=n_steps+1)
        
        for pos in interval_positions
            # Calculate recombination fractions
            d_left = pos - pos_left
            d_right = pos_right - pos
            
            # Haldane's inverse map function
            r_left = 0.5 * (1.0 - exp(-2.0 * d_left / 100.0))
            r_right = 0.5 * (1.0 - exp(-2.0 * d_right / 100.0))
            
            # Calculate conditional probabilities
            probs = calculate_conditional_probs(
                genotypes[:, j], genotypes[:, j+1],
                r_left, r_right, design
            )
            
            # Run EM
            if design == :backcross
                result = em_qtl_backcross(phenotypes, probs, max_iter=max_iter)
                effect = (a = (result.mu[1] - result.mu[2]) / 2,)
            else
                result = em_qtl_f2(phenotypes, probs, max_iter=max_iter)
                effect = (a = result.a, d = result.d)
            end
            
            # Calculate LOD
            lod = lod_score(result.log_lik, log_lik_null)
            
            push!(positions, pos)
            push!(lod_values, max(0.0, lod))  # LOD should be non-negative
            push!(effects, effect)
            push!(log_liks, result.log_lik)
        end
    end
    
    # Find peak
    max_idx = argmax(lod_values)
    
    return (positions=positions,
            lod=lod_values,
            effects=effects,
            log_likelihoods=log_liks,
            log_lik_null=log_lik_null,
            max_lod=lod_values[max_idx],
            max_position=positions[max_idx],
            max_effects=effects[max_idx])
end

"""
    calculate_conditional_probs(left_marker, right_marker, r_left, r_right, design)

Helper function to calculate conditional probabilities.
"""
function calculate_conditional_probs(left_marker::Vector{Int}, 
                                      right_marker::Vector{Int},
                                      r_left::Float64, r_right::Float64,
                                      design::Symbol)
    n = length(left_marker)
    
    if design == :backcross
        probs = zeros(n, 2)
        for i in 1:n
            if left_marker[i] < 0 || right_marker[i] < 0
                probs[i, :] .= 0.5
            else
                probs[i, :] = bc_cond_prob(left_marker[i], right_marker[i], r_left, r_right)
            end
        end
        return probs
    else  # F2
        probs = zeros(n, 3)
        for i in 1:n
            if left_marker[i] < 0 || right_marker[i] < 0
                probs[i, :] .= [0.25, 0.5, 0.25]
            else
                probs[i, :] = f2_cond_prob(left_marker[i], right_marker[i], r_left, r_right)
            end
        end
        return probs
    end
end

function bc_cond_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)
    NR_L, NR_R = 1-r_left, 1-r_right
    
    if ml == 0 && mr == 0
        p = [NR_L * NR_R, r_left * r_right]
    elseif ml == 0 && mr == 1
        p = [NR_L * r_right, r_left * NR_R]
    elseif ml == 1 && mr == 0
        p = [r_left * NR_R, NR_L * r_right]
    else  # ml == 1 && mr == 1
        p = [r_left * r_right, NR_L * NR_R]
    end
    
    return p ./ sum(p)
end

function f2_cond_prob(ml::Int, mr::Int, r_left::Float64, r_right::Float64)
    # Simplified F2 probabilities
    prior = [0.25, 0.5, 0.25]
    p = copy(prior)
    
    # This is a simplification - full implementation needs complete transition tables
    return p
end

"""
    lod_support_interval(positions::Vector{Float64}, lod::Vector{Float64};
                          drop::Float64=1.5)

Calculate LOD support interval for QTL position.

# Mathematical Background
The x-LOD support interval contains all positions where:
LOD(position) > max(LOD) - x

Common values: 1.5-LOD (approximates 95% CI), 2-LOD

# Returns
Named tuple with interval boundaries
"""
function lod_support_interval(positions::Vector{Float64}, lod::Vector{Float64};
                               drop::Float64=1.5)
    max_lod, max_idx = findmax(lod)
    threshold = max_lod - drop
    
    # Find left boundary
    left_idx = max_idx
    for i in max_idx:-1:1
        if lod[i] >= threshold
            left_idx = i
        else
            break
        end
    end
    
    # Find right boundary
    right_idx = max_idx
    for i in max_idx:length(lod)
        if lod[i] >= threshold
            right_idx = i
        else
            break
        end
    end
    
    return (peak_position=positions[max_idx],
            peak_lod=max_lod,
            left_position=positions[left_idx],
            right_position=positions[right_idx],
            interval_width=positions[right_idx] - positions[left_idx],
            drop=drop)
end

end # module MLE
