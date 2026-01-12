# =============================================================================
# Composite Interval Mapping Module
# Chapter 13: Composite QTL Mapping
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module Composite

using Statistics
using LinearAlgebra
using Distributions

export composite_interval_mapping, cim_scan,
       forward_cofactor_selection, backward_cofactor_selection,
       stepwise_cofactor_selection

# =============================================================================
# Section 13.1: Cofactor Selection
# =============================================================================

"""
    forward_cofactor_selection(phenotypes::Vector{Float64}, 
                                genotypes::Matrix{Int};
                                alpha_in::Float64=0.05,
                                max_cofactors::Int=10)

Forward selection of marker cofactors for CIM.

# Mathematical Background
Sequentially adds markers that are significantly associated with the trait:
1. Start with no cofactors
2. For each remaining marker, fit model and test
3. Add marker with lowest p-value if p < alpha_in
4. Repeat until no markers meet criterion

# Arguments
- `phenotypes`: Trait values
- `genotypes`: Marker genotype matrix
- `alpha_in`: Significance threshold for adding cofactors
- `max_cofactors`: Maximum number of cofactors to select

# Returns
Vector of selected marker indices
"""
function forward_cofactor_selection(phenotypes::Vector{Float64}, 
                                     genotypes::Matrix{Int};
                                     alpha_in::Float64=0.05,
                                     max_cofactors::Int=10)
    n_ind, n_markers = size(genotypes)
    
    # Handle missing phenotypes
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    X_all = Float64.(genotypes[valid, :])
    
    selected = Int[]
    remaining = collect(1:n_markers)
    
    # Current model: just intercept
    X_current = ones(sum(valid), 1)
    
    for _ in 1:max_cofactors
        best_marker = 0
        best_pvalue = 1.0
        
        for m in remaining
            # Add marker to model
            X_test = hcat(X_current, X_all[:, m])
            
            # Fit regression
            try
                beta = X_test \ y
                y_pred = X_test * beta
                residuals = y .- y_pred
                
                # F-test for the new marker
                n = length(y)
                k_full = size(X_test, 2)
                k_reduced = size(X_current, 2)
                
                # SS for models
                ss_full = sum(residuals.^2)
                
                beta_reduced = X_current \ y
                y_pred_reduced = X_current * beta_reduced
                ss_reduced = sum((y .- y_pred_reduced).^2)
                
                # F-statistic
                df1 = k_full - k_reduced
                df2 = n - k_full
                
                if df2 > 0 && ss_full > 0
                    f_stat = ((ss_reduced - ss_full) / df1) / (ss_full / df2)
                    p_value = ccdf(FDist(df1, df2), f_stat)
                    
                    if p_value < best_pvalue
                        best_pvalue = p_value
                        best_marker = m
                    end
                end
            catch
                continue
            end
        end
        
        # Check if best marker meets criterion
        if best_marker > 0 && best_pvalue < alpha_in
            push!(selected, best_marker)
            filter!(x -> x != best_marker, remaining)
            X_current = hcat(X_current, X_all[:, best_marker])
        else
            break
        end
    end
    
    return selected
end

"""
    backward_cofactor_selection(phenotypes::Vector{Float64}, 
                                 genotypes::Matrix{Int},
                                 initial_markers::Vector{Int};
                                 alpha_out::Float64=0.05)

Backward elimination of marker cofactors.

# Mathematical Background
Sequentially removes markers that are not significantly associated:
1. Start with full model containing initial_markers
2. Test each marker for significance
3. Remove marker with highest p-value if p > alpha_out
4. Repeat until all remaining markers are significant

# Returns
Vector of remaining marker indices
"""
function backward_cofactor_selection(phenotypes::Vector{Float64}, 
                                      genotypes::Matrix{Int},
                                      initial_markers::Vector{Int};
                                      alpha_out::Float64=0.05)
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    X_all = Float64.(genotypes[valid, :])
    
    selected = copy(initial_markers)
    
    while length(selected) > 0
        worst_marker = 0
        worst_pvalue = 0.0
        
        for (idx, m) in enumerate(selected)
            # Build model without this marker
            other_markers = [selected[j] for j in 1:length(selected) if j != idx]
            
            if isempty(other_markers)
                X_reduced = ones(sum(valid), 1)
            else
                X_reduced = hcat(ones(sum(valid)), X_all[:, other_markers])
            end
            
            X_full = hcat(ones(sum(valid)), X_all[:, selected])
            
            try
                # Fit both models
                beta_full = X_full \ y
                beta_reduced = X_reduced \ y
                
                ss_full = sum((y .- X_full * beta_full).^2)
                ss_reduced = sum((y .- X_reduced * beta_reduced).^2)
                
                n = length(y)
                df1 = 1
                df2 = n - size(X_full, 2)
                
                if df2 > 0 && ss_full > 0
                    f_stat = ((ss_reduced - ss_full) / df1) / (ss_full / df2)
                    p_value = ccdf(FDist(df1, df2), f_stat)
                    
                    if p_value > worst_pvalue
                        worst_pvalue = p_value
                        worst_marker = m
                    end
                end
            catch
                continue
            end
        end
        
        # Remove worst marker if not significant
        if worst_marker > 0 && worst_pvalue > alpha_out
            filter!(x -> x != worst_marker, selected)
        else
            break
        end
    end
    
    return selected
end

"""
    stepwise_cofactor_selection(phenotypes::Vector{Float64}, 
                                 genotypes::Matrix{Int};
                                 alpha_in::Float64=0.05,
                                 alpha_out::Float64=0.10,
                                 max_iter::Int=50)

Stepwise selection combining forward and backward steps.

# Returns
Vector of selected marker indices
"""
function stepwise_cofactor_selection(phenotypes::Vector{Float64}, 
                                      genotypes::Matrix{Int};
                                      alpha_in::Float64=0.05,
                                      alpha_out::Float64=0.10,
                                      max_iter::Int=50)
    # Start with forward selection
    selected = forward_cofactor_selection(phenotypes, genotypes, 
                                          alpha_in=alpha_in, max_cofactors=max_iter)
    
    # Refine with backward elimination
    if !isempty(selected)
        selected = backward_cofactor_selection(phenotypes, genotypes, selected,
                                               alpha_out=alpha_out)
    end
    
    return selected
end

# =============================================================================
# Section 13.2: Composite Interval Mapping
# =============================================================================

"""
    composite_interval_mapping(phenotypes::Vector{Float64},
                                genotypes::Matrix{Int},
                                map_positions::Vector{Float64},
                                cofactors::Vector{Int};
                                design::Symbol=:backcross,
                                window::Float64=10.0)

Perform CIM at a single position with specified cofactors.

# Mathematical Background
CIM model:
y = μ + β*x* + Σⱼ βⱼxⱼ + ε

where:
- x* is the QTL genotype (or conditional probability)
- xⱼ are cofactor marker genotypes
- Cofactors within 'window' cM of test position are excluded

# Arguments
- `cofactors`: Selected background marker indices
- `window`: Distance (cM) to exclude nearby cofactors

# Returns
Named tuple with CIM results
"""
function composite_interval_mapping(phenotypes::Vector{Float64},
                                     genotypes::Matrix{Int},
                                     map_positions::Vector{Float64},
                                     cofactors::Vector{Int},
                                     test_position::Float64,
                                     qtl_probs::Vector{Float64};
                                     design::Symbol=:backcross,
                                     window::Float64=10.0)
    n = length(phenotypes)
    
    # Handle missing data
    valid = .!isnan.(phenotypes)
    y = phenotypes[valid]
    n_valid = sum(valid)
    
    # Build design matrix
    # Intercept + QTL effect + cofactors (excluding those near test position)
    
    # Select cofactors outside window
    active_cofactors = filter(c -> abs(map_positions[c] - test_position) > window, 
                               cofactors)
    
    # Design matrix
    X_qtl = qtl_probs[valid]
    X_cof = Float64.(genotypes[valid, active_cofactors])
    
    X = hcat(ones(n_valid), X_qtl)
    if !isempty(active_cofactors)
        X = hcat(X, X_cof)
    end
    
    # Fit model with QTL
    try
        beta_full = X \ y
        y_pred_full = X * beta_full
        ss_full = sum((y .- y_pred_full).^2)
        
        # Fit reduced model (without QTL)
        X_reduced = hcat(ones(n_valid))
        if !isempty(active_cofactors)
            X_reduced = hcat(X_reduced, X_cof)
        end
        
        beta_reduced = X_reduced \ y
        y_pred_reduced = X_reduced * beta_reduced
        ss_reduced = sum((y .- y_pred_reduced).^2)
        
        # F-test
        df1 = 1  # QTL
        df2 = n_valid - size(X, 2)
        
        if df2 > 0 && ss_full > 0
            f_stat = ((ss_reduced - ss_full) / df1) / (ss_full / df2)
            p_value = ccdf(FDist(df1, df2), f_stat)
            
            # LOD approximation
            r_squared = 1.0 - ss_full / sum((y .- mean(y)).^2)
            lod = (n_valid / 2.0) * log10(1.0 + f_stat * df1 / df2)
            
            # QTL effect
            qtl_effect = beta_full[2]
            
            return (lod=lod, f_stat=f_stat, p_value=p_value,
                    qtl_effect=qtl_effect, r_squared=r_squared,
                    n_cofactors=length(active_cofactors),
                    residual_var=ss_full/df2, n=n_valid, converged=true)
        end
    catch e
        return (lod=0.0, f_stat=0.0, p_value=1.0,
                qtl_effect=0.0, r_squared=0.0,
                n_cofactors=0, error=string(e), converged=false)
    end
    
    return (lod=0.0, f_stat=0.0, p_value=1.0, converged=false)
end

"""
    cim_scan(phenotypes::Vector{Float64},
              genotypes::Matrix{Int},
              map_positions::Vector{Float64};
              design::Symbol=:backcross,
              step::Float64=1.0,
              window::Float64=10.0,
              cofactor_method::Symbol=:forward)

Perform genome-wide CIM scan.

# Arguments
- `step`: Scanning step size (cM)
- `window`: Window size to exclude nearby cofactors
- `cofactor_method`: :forward, :backward, or :stepwise

# Returns
Named tuple with complete CIM scan results
"""
function cim_scan(phenotypes::Vector{Float64},
                   genotypes::Matrix{Int},
                   map_positions::Vector{Float64};
                   design::Symbol=:backcross,
                   step::Float64=1.0,
                   window::Float64=10.0,
                   cofactor_method::Symbol=:forward)
    n_ind, n_markers = size(genotypes)
    
    # Select cofactors
    if cofactor_method == :forward
        cofactors = forward_cofactor_selection(phenotypes, genotypes)
    elseif cofactor_method == :backward
        all_markers = collect(1:n_markers)
        cofactors = backward_cofactor_selection(phenotypes, genotypes, all_markers)
    else
        cofactors = stepwise_cofactor_selection(phenotypes, genotypes)
    end
    
    # Results storage
    positions = Float64[]
    lod_values = Float64[]
    effects = Float64[]
    
    # Scan each interval
    for j in 1:(n_markers-1)
        pos_left = map_positions[j]
        pos_right = map_positions[j+1]
        interval_length = pos_right - pos_left
        
        if interval_length <= 0
            continue
        end
        
        n_steps = max(1, Int(ceil(interval_length / step)))
        interval_positions = range(pos_left, pos_right, length=n_steps+1)
        
        for pos in interval_positions
            # Calculate conditional probabilities for QTL
            d_left = pos - pos_left
            d_right = pos_right - pos
            
            r_left = 0.5 * (1.0 - exp(-2.0 * d_left / 100.0))
            r_right = 0.5 * (1.0 - exp(-2.0 * d_right / 100.0))
            
            # Simplified probability calculation
            qtl_probs = zeros(n_ind)
            for i in 1:n_ind
                ml, mr = genotypes[i, j], genotypes[i, j+1]
                if ml >= 0 && mr >= 0
                    # Simple additive coding based on flanking markers
                    qtl_probs[i] = (1-r_left) * ml + r_left * (1-ml) +
                                   (1-r_right) * mr + r_right * (1-mr)
                    qtl_probs[i] /= 2.0
                else
                    qtl_probs[i] = 0.5
                end
            end
            
            # Run CIM
            result = composite_interval_mapping(
                phenotypes, genotypes, map_positions, cofactors,
                pos, qtl_probs,
                design=design, window=window
            )
            
            push!(positions, pos)
            push!(lod_values, result.lod)
            push!(effects, result.converged ? result.qtl_effect : 0.0)
        end
    end
    
    # Find peak
    max_idx = argmax(lod_values)
    
    return (positions=positions,
            lod=lod_values,
            effects=effects,
            cofactors=cofactors,
            max_lod=lod_values[max_idx],
            max_position=positions[max_idx],
            max_effect=effects[max_idx],
            n_cofactors=length(cofactors))
end

end # module Composite
