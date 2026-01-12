# =============================================================================
# Outbred Pedigree QTL Mapping Module
# Chapter 14: QTL Mapping in Outbred Pedigrees
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module Outbred

using Statistics
using LinearAlgebra
using Distributions

export build_pedigree, calculate_kinship_matrix, calculate_ibd_matrix,
       haseman_elston_regression, variance_component_analysis,
       mixed_model_qtl, animal_model

# =============================================================================
# Section 14.1: Pedigree Structure
# =============================================================================

"""
    Pedigree

Structure to represent a pedigree with relationships.
"""
struct Pedigree
    ids::Vector{String}
    sire_ids::Vector{Union{String, Nothing}}
    dam_ids::Vector{Union{String, Nothing}}
    sex::Vector{Symbol}  # :male, :female, :unknown
    generation::Vector{Int}
    
    function Pedigree(ids, sires, dams, sex=nothing, generation=nothing)
        n = length(ids)
        @assert length(sires) == n
        @assert length(dams) == n
        
        if sex === nothing
            sex = fill(:unknown, n)
        end
        if generation === nothing
            # Infer generation from pedigree structure
            generation = infer_generations(ids, sires, dams)
        end
        
        new(ids, sires, dams, sex, generation)
    end
end

"""
    build_pedigree(ids::Vector{String}, sires::Vector, dams::Vector)

Construct a Pedigree object from basic information.

# Arguments
- `ids`: Individual identifiers
- `sires`: Sire (father) IDs (nothing or "" for founders)
- `dams`: Dam (mother) IDs (nothing or "" for founders)

# Returns
Pedigree object
"""
function build_pedigree(ids::Vector{String}, sires::Vector, dams::Vector)
    # Convert empty strings to nothing
    sire_ids = [s == "" || s === missing ? nothing : string(s) for s in sires]
    dam_ids = [d == "" || d === missing ? nothing : string(d) for d in dams]
    
    return Pedigree(ids, sire_ids, dam_ids)
end

"""
    infer_generations(ids, sires, dams)

Infer generation numbers from pedigree structure.
Founders are generation 0, their offspring are generation 1, etc.
"""
function infer_generations(ids, sires, dams)
    n = length(ids)
    id_to_idx = Dict(id => i for (i, id) in enumerate(ids))
    
    generation = fill(-1, n)
    
    # Founders have no parents in the pedigree
    for i in 1:n
        is_founder = true
        if sires[i] !== nothing && haskey(id_to_idx, sires[i])
            is_founder = false
        end
        if dams[i] !== nothing && haskey(id_to_idx, dams[i])
            is_founder = false
        end
        
        if is_founder
            generation[i] = 0
        end
    end
    
    # Propagate generations
    changed = true
    while changed
        changed = false
        for i in 1:n
            if generation[i] == -1
                parent_gen = -1
                
                if sires[i] !== nothing && haskey(id_to_idx, sires[i])
                    sire_gen = generation[id_to_idx[sires[i]]]
                    if sire_gen >= 0
                        parent_gen = max(parent_gen, sire_gen)
                    end
                end
                
                if dams[i] !== nothing && haskey(id_to_idx, dams[i])
                    dam_gen = generation[id_to_idx[dams[i]]]
                    if dam_gen >= 0
                        parent_gen = max(parent_gen, dam_gen)
                    end
                end
                
                if parent_gen >= 0
                    generation[i] = parent_gen + 1
                    changed = true
                end
            end
        end
    end
    
    # Assign remaining as founders
    generation[generation .== -1] .= 0
    
    return generation
end

# =============================================================================
# Section 14.2: Kinship and IBD Coefficients
# =============================================================================

"""
    calculate_kinship_matrix(pedigree::Pedigree)

Calculate the kinship (relationship) matrix from pedigree.

# Mathematical Background
The kinship coefficient φᵢⱼ is the probability that a randomly 
sampled allele from individual i is IBD to a randomly sampled 
allele from individual j.

Recursive calculation:
- φᵢᵢ = (1 + φ_sire,dam) / 2  (self-kinship includes inbreeding)
- φᵢⱼ = (φᵢ,sire_j + φᵢ,dam_j) / 2

The additive relationship matrix A = 2Φ

# Returns
Kinship matrix (n × n)
"""
function calculate_kinship_matrix(pedigree::Pedigree)
    n = length(pedigree.ids)
    id_to_idx = Dict(id => i for (i, id) in enumerate(pedigree.ids))
    
    # Initialize kinship matrix
    Phi = zeros(n, n)
    
    # Process individuals in order (founders first assumed)
    for i in 1:n
        # Self-kinship
        sire_idx = pedigree.sire_ids[i] !== nothing && haskey(id_to_idx, pedigree.sire_ids[i]) ? 
                   id_to_idx[pedigree.sire_ids[i]] : nothing
        dam_idx = pedigree.dam_ids[i] !== nothing && haskey(id_to_idx, pedigree.dam_ids[i]) ? 
                  id_to_idx[pedigree.dam_ids[i]] : nothing
        
        if sire_idx !== nothing && dam_idx !== nothing
            # Non-founder: self-kinship = (1 + F) / 2 = (1 + φ_sire,dam) / 2
            Phi[i, i] = 0.5 * (1.0 + Phi[sire_idx, dam_idx])
        else
            # Founder: assume non-inbred
            Phi[i, i] = 0.5
        end
        
        # Kinship with previous individuals
        for j in 1:(i-1)
            if sire_idx !== nothing && dam_idx !== nothing
                Phi[i, j] = 0.5 * (Phi[j, sire_idx] + Phi[j, dam_idx])
            elseif sire_idx !== nothing
                Phi[i, j] = 0.5 * Phi[j, sire_idx]
            elseif dam_idx !== nothing
                Phi[i, j] = 0.5 * Phi[j, dam_idx]
            else
                Phi[i, j] = 0.0
            end
            Phi[j, i] = Phi[i, j]
        end
    end
    
    return Phi
end

"""
    calculate_additive_relationship_matrix(pedigree::Pedigree)

Calculate the additive genetic relationship matrix A = 2Φ.

# Returns
Relationship matrix A where Aᵢⱼ is the coefficient of relationship
"""
function calculate_additive_relationship_matrix(pedigree::Pedigree)
    return 2.0 * calculate_kinship_matrix(pedigree)
end

"""
    calculate_ibd_matrix(genotypes::Matrix{Int}, map_positions::Vector{Float64})

Calculate IBD sharing matrix between individuals at marker positions.

# Mathematical Background
IBD (Identity by Descent) probability can be estimated from marker data
using methods like the IBDLD approach or simple IBS (Identity by State)
as a proxy.

For a proper IBD estimate, we would need multi-point analysis considering
the map.

# Returns
IBD matrix (n × n)
"""
function calculate_ibd_matrix(genotypes::Matrix{Int}; method::Symbol=:ibs)
    n_ind, n_markers = size(genotypes)
    
    if method == :ibs
        # Use IBS as proxy for IBD
        ibd = zeros(n_ind, n_ind)
        
        for i in 1:n_ind
            for j in i:n_ind
                shared = 0
                total = 0
                
                for m in 1:n_markers
                    gi, gj = genotypes[i, m], genotypes[j, m]
                    if gi >= 0 && gj >= 0
                        total += 1
                        if gi == gj
                            shared += 1
                        end
                    end
                end
                
                ibd_ij = total > 0 ? shared / total : 0.5
                ibd[i, j] = ibd_ij
                ibd[j, i] = ibd_ij
            end
        end
        
        return ibd
    else
        error("Unknown method: $method")
    end
end

# =============================================================================
# Section 14.3: Haseman-Elston Regression
# =============================================================================

"""
    haseman_elston_regression(phenotypes::Vector{Float64},
                               ibd_matrix::Matrix{Float64};
                               method::Symbol=:classic)

Haseman-Elston regression for QTL linkage analysis in outbred pedigrees.

# Mathematical Background
Classic H-E regresses squared phenotype difference on IBD:
(Yᵢ - Yⱼ)² = α + β × π̂ᵢⱼ + ε

where π̂ᵢⱼ is the estimated IBD sharing between relatives i and j.

Under linkage: β < 0 (more similar phenotypes when more IBD sharing)
Test: H₀: β = 0 vs H₁: β < 0

Revised H-E uses mean-corrected product:
(Yᵢ - μ)(Yⱼ - μ) = α + β × π̂ᵢⱼ + ε

# Arguments
- `method`: :classic or :revised

# Returns
Named tuple with regression results
"""
function haseman_elston_regression(phenotypes::Vector{Float64},
                                    ibd_matrix::Matrix{Float64};
                                    method::Symbol=:classic)
    n = length(phenotypes)
    
    # Create sib pairs
    pairs_y = Float64[]
    pairs_ibd = Float64[]
    
    mu = mean(filter(!isnan, phenotypes))
    
    for i in 1:n
        for j in (i+1):n
            if isnan(phenotypes[i]) || isnan(phenotypes[j])
                continue
            end
            
            if ibd_matrix[i, j] > 0  # Only consider related pairs
                if method == :classic
                    # Squared difference
                    y_dep = (phenotypes[i] - phenotypes[j])^2
                else  # Revised
                    # Mean-corrected product
                    y_dep = (phenotypes[i] - mu) * (phenotypes[j] - mu)
                end
                
                push!(pairs_y, y_dep)
                push!(pairs_ibd, ibd_matrix[i, j])
            end
        end
    end
    
    n_pairs = length(pairs_y)
    
    if n_pairs < 3
        return (slope=0.0, intercept=0.0, p_value=1.0, n_pairs=n_pairs,
                error="Insufficient pairs")
    end
    
    # Simple linear regression
    x = pairs_ibd
    y = pairs_y
    
    x_mean = mean(x)
    y_mean = mean(y)
    
    cov_xy = sum((x .- x_mean) .* (y .- y_mean))
    var_x = sum((x .- x_mean).^2)
    
    if var_x ≈ 0.0
        return (slope=0.0, intercept=y_mean, p_value=1.0, n_pairs=n_pairs)
    end
    
    slope = cov_xy / var_x
    intercept = y_mean - slope * x_mean
    
    # Residuals and SE
    y_pred = slope .* x .+ intercept
    ss_residual = sum((y .- y_pred).^2)
    mse = ss_residual / (n_pairs - 2)
    se_slope = sqrt(mse / var_x)
    
    # t-test (one-sided for classic, two-sided for revised)
    t_stat = slope / se_slope
    
    if method == :classic
        p_value = cdf(TDist(n_pairs - 2), t_stat)  # One-sided (expect β < 0)
    else
        p_value = 2 * ccdf(TDist(n_pairs - 2), abs(t_stat))  # Two-sided
    end
    
    # LOD score approximation
    lod = abs(t_stat^2) / (2 * log(10))
    
    return (slope = slope,
            intercept = intercept,
            se_slope = se_slope,
            t_stat = t_stat,
            p_value = p_value,
            lod = lod,
            n_pairs = n_pairs,
            method = method)
end

# =============================================================================
# Section 14.4: Variance Component Analysis
# =============================================================================

"""
    variance_component_analysis(phenotypes::Vector{Float64},
                                 relationship_matrix::Matrix{Float64};
                                 max_iter::Int=100, tol::Float64=1e-6)

Estimate variance components using REML.

# Mathematical Background
Mixed model: y = Xβ + Zu + e

where:
- X is design matrix for fixed effects
- Z relates observations to genetic values u
- u ~ N(0, Aσ²_g)
- e ~ N(0, Iσ²_e)

Variance of y: V = ZAZ'σ²_g + Iσ²_e

REML iteratively estimates σ²_g and σ²_e.

# Returns
Named tuple with variance component estimates
"""
function variance_component_analysis(phenotypes::Vector{Float64},
                                      relationship_matrix::Matrix{Float64};
                                      max_iter::Int=100, tol::Float64=1e-6)
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    n = length(y)
    
    A = relationship_matrix[valid, valid]
    
    # Initialize variance components
    sigma2_p = var(y)
    sigma2_g = 0.5 * sigma2_p
    sigma2_e = 0.5 * sigma2_p
    
    log_lik_old = -Inf
    
    for iter in 1:max_iter
        # Construct V matrix
        V = sigma2_g * A + sigma2_e * I(n)
        
        # Inverse of V
        try
            V_inv = inv(V)
        catch
            break  # Singular matrix
        end
        
        # Fixed effects (intercept only)
        X = ones(n, 1)
        
        # GLS estimate of β
        XtVinv = X' * V_inv
        beta = (XtVinv * X) \ (XtVinv * y)
        
        # Residuals
        r = y .- X * beta
        
        # REML log-likelihood
        log_det_V = logdet(V)
        log_det_XtVX = log(det(X' * V_inv * X))
        log_lik = -0.5 * (log_det_V + log_det_XtVX + r' * V_inv * r)
        
        # Check convergence
        if abs(log_lik - log_lik_old) < tol
            h2 = sigma2_g / (sigma2_g + sigma2_e)
            return (sigma2_genetic = sigma2_g,
                    sigma2_environmental = sigma2_e,
                    heritability = h2,
                    log_likelihood = log_lik,
                    converged = true,
                    n_iter = iter)
        end
        log_lik_old = log_lik
        
        # Update variance components (AI-REML or EM-like update)
        # Simplified EM-style update
        P = V_inv - V_inv * X * inv(X' * V_inv * X) * X' * V_inv
        
        # Gradients
        dL_dg = -0.5 * (tr(P * A) - r' * V_inv * A * V_inv * r)
        dL_de = -0.5 * (tr(P) - r' * V_inv * V_inv * r)
        
        # Simple gradient update (could use AI hessian for faster convergence)
        sigma2_g = max(0.001, sigma2_g + 0.1 * dL_dg)
        sigma2_e = max(0.001, sigma2_e + 0.1 * dL_de)
    end
    
    h2 = sigma2_g / (sigma2_g + sigma2_e)
    return (sigma2_genetic = sigma2_g,
            sigma2_environmental = sigma2_e,
            heritability = h2,
            log_likelihood = log_lik_old,
            converged = false,
            n_iter = max_iter)
end

"""
    animal_model(phenotypes::Vector{Float64},
                  pedigree::Pedigree;
                  fixed_effects::Matrix{Float64}=nothing)

Fit the animal model for genetic evaluation.

# Mathematical Background
y = Xβ + Za + e

where:
- a ~ N(0, Aσ²_a) are breeding values
- A is the additive relationship matrix

BLUPs of breeding values:
â = σ²_a × A × Z' × V⁻¹(y - Xβ̂)

# Returns
Named tuple with breeding values and variance components
"""
function animal_model(phenotypes::Vector{Float64},
                       pedigree::Pedigree;
                       fixed_effects::Union{Matrix{Float64}, Nothing}=nothing)
    n = length(phenotypes)
    
    # Calculate relationship matrix
    A = calculate_additive_relationship_matrix(pedigree)
    
    # Get variance components
    vc = variance_component_analysis(phenotypes, A)
    
    if !vc.converged
        @warn "Variance component estimation did not converge"
    end
    
    sigma2_a = vc.sigma2_genetic
    sigma2_e = vc.sigma2_environmental
    
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    A_valid = A[valid, valid]
    n_valid = sum(valid)
    
    # Design matrices
    if fixed_effects === nothing
        X = ones(n_valid, 1)
    else
        X = hcat(ones(n_valid), fixed_effects[valid, :])
    end
    
    Z = I(n_valid)  # Identity for simple case
    
    # Mixed model equations
    V = sigma2_a * A_valid + sigma2_e * I(n_valid)
    V_inv = inv(V)
    
    # BLUE of fixed effects
    XtVinv = X' * V_inv
    beta = (XtVinv * X) \ (XtVinv * y)
    
    # BLUP of breeding values
    r = y - X * beta
    breeding_values = sigma2_a * A_valid * V_inv * r
    
    # Full breeding values (including non-phenotyped)
    full_ebv = zeros(n)
    full_ebv[valid] = breeding_values
    
    # Reliability (accuracy squared)
    # Approximation: r² ≈ 1 - PEV/σ²_a
    
    return (breeding_values = full_ebv,
            fixed_effects = beta,
            variance_components = vc,
            heritability = vc.heritability,
            mean = mean(y))
end

"""
    mixed_model_qtl(phenotypes::Vector{Float64},
                     genotypes::Matrix{Int},
                     pedigree::Pedigree,
                     map_positions::Vector{Float64};
                     step::Float64=1.0)

QTL mapping using mixed model with polygenic effect.

# Mathematical Background
Model: y = Xβ + Mg + Za + e

where:
- M is marker genotype (design matrix for QTL)
- g is QTL effect
- a ~ N(0, Aσ²_a) is polygenic effect
- e ~ N(0, Iσ²_e)

This accounts for population structure and relationships when
testing for QTL effects.

# Returns
Scan results
"""
function mixed_model_qtl(phenotypes::Vector{Float64},
                          genotypes::Matrix{Int},
                          pedigree::Pedigree,
                          map_positions::Vector{Float64};
                          step::Float64=1.0)
    n_ind, n_markers = size(genotypes)
    
    # Calculate relationship matrix
    A = calculate_additive_relationship_matrix(pedigree)
    
    # Get baseline variance components
    vc = variance_component_analysis(phenotypes, A)
    
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    A_valid = A[valid, valid]
    geno_valid = Float64.(genotypes[valid, :])
    n_valid = sum(valid)
    
    # Fixed effect: intercept
    X = ones(n_valid, 1)
    
    # Results storage
    positions = Float64[]
    lod_values = Float64[]
    effects = Float64[]
    
    # Scan markers
    for j in 1:n_markers
        # Add marker as fixed effect
        marker_geno = geno_valid[:, j]
        X_test = hcat(X, marker_geno)
        
        sigma2_a = vc.sigma2_genetic
        sigma2_e = vc.sigma2_environmental
        
        # Variance matrix
        V = sigma2_a * A_valid + sigma2_e * I(n_valid)
        
        try
            V_inv = inv(V)
            
            # GLS
            XtVinv = X_test' * V_inv
            XtVinvX = XtVinv * X_test
            beta = XtVinvX \ (XtVinv * y)
            
            # Log-likelihood with marker
            r_full = y - X_test * beta
            ll_full = -0.5 * (logdet(V) + r_full' * V_inv * r_full)
            
            # Log-likelihood without marker
            XtVinv_null = X' * V_inv
            beta_null = (XtVinv_null * X) \ (XtVinv_null * y)
            r_null = y - X * beta_null
            ll_null = -0.5 * (logdet(V) + r_null' * V_inv * r_null)
            
            # LOD
            lod = (ll_full - ll_null) / log(10)
            
            push!(positions, map_positions[j])
            push!(lod_values, max(0.0, lod))
            push!(effects, beta[2])  # Marker effect
            
        catch
            push!(positions, map_positions[j])
            push!(lod_values, 0.0)
            push!(effects, 0.0)
        end
    end
    
    max_idx = argmax(lod_values)
    
    return (positions = positions,
            lod = lod_values,
            effects = effects,
            max_lod = lod_values[max_idx],
            max_position = positions[max_idx],
            max_effect = effects[max_idx],
            heritability = vc.heritability)
end

end # module Outbred
