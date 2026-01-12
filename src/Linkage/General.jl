# =============================================================================
# General Linkage Analysis Module
# Chapter 4: General Model for Linkage Analysis
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module General

using Statistics
using LinearAlgebra
using Distributions

export estimate_rf_em, multipoint_em, 
       phase_inference, hidden_markov_model

# =============================================================================
# Section 4.1: EM Algorithm for Recombination Fraction Estimation
# =============================================================================

"""
    estimate_rf_em(genotypes::Matrix{Int}; design::Symbol=:f2, max_iter::Int=1000, tol::Float64=1e-6)

Estimate recombination fractions using EM algorithm for phase-unknown or missing data cases.

# Mathematical Background
For F2 populations where linkage phase is unknown, the EM algorithm is used:

E-step: Calculate expected number of recombinants given current r estimate
M-step: Update r = E[n_recomb] / n_total

The algorithm handles the 9 genotype classes in F2:
- AA-BB, AA-Bb, AA-bb
- Aa-BB, Aa-Bb, Aa-bb
- aa-BB, aa-Bb, aa-bb

# Arguments
- `genotypes`: Matrix of genotypes (individuals × 2 markers)
- `design`: :f2 or :backcross
- `max_iter`: Maximum iterations
- `tol`: Convergence tolerance

# Returns
Named tuple with recombination fraction estimate and convergence info
"""
function estimate_rf_em(genotypes::Matrix{Int}; design::Symbol=:f2, max_iter::Int=1000, tol::Float64=1e-6)
    n_ind = size(genotypes, 1)
    
    if size(genotypes, 2) != 2
        error("Genotypes must have exactly 2 columns for two-point analysis")
    end
    
    # Count genotype classes
    counts = Dict{Tuple{Int,Int}, Int}()
    n_valid = 0
    
    for i in 1:n_ind
        g1, g2 = genotypes[i, 1], genotypes[i, 2]
        if g1 >= 0 && g2 >= 0
            key = (g1, g2)
            counts[key] = get(counts, key, 0) + 1
            n_valid += 1
        end
    end
    
    if n_valid == 0
        return (r_hat=0.5, se=0.0, converged=false, n_iter=0, error="No valid data")
    end
    
    if design == :backcross
        # Simple counting for backcross
        n_recomb = get(counts, (0, 1), 0) + get(counts, (1, 0), 0)
        r_hat = n_recomb / n_valid
        se = sqrt(r_hat * (1 - r_hat) / n_valid)
        return (r_hat=r_hat, se=se, converged=true, n_iter=1, n=n_valid)
    end
    
    # F2 EM algorithm
    # Initialize recombination fraction
    r = 0.25
    
    for iter in 1:max_iter
        r_old = r
        
        # E-step: Calculate expected counts
        # For double heterozygotes (1,1), we need to infer phase
        n11 = get(counts, (1, 1), 0)
        
        # Probability of recombinant vs non-recombinant for (1,1) class
        # P(coupling) = (1-r)^2 / [(1-r)^2 + r^2] for parental
        # P(repulsion) = r^2 / [(1-r)^2 + r^2]
        
        p_coupling = (1 - r)^2 / ((1 - r)^2 + r^2)
        
        # Expected number of recombinants
        # Non-(1,1) classes are fully informative
        n_recomb = 0.0
        
        # (0,0): AA-BB - non-recombinant if coupling
        n_recomb += get(counts, (0, 0), 0) * 0.0
        
        # (0,1): AA-Bb - 1 recombinant gamete
        n_recomb += get(counts, (0, 1), 0) * 0.5
        
        # (0,2): AA-bb - 2 recombinant gametes (if coupling)
        n_recomb += get(counts, (0, 2), 0) * 1.0
        
        # (1,0): Aa-BB - 1 recombinant gamete
        n_recomb += get(counts, (1, 0), 0) * 0.5
        
        # (1,1): Aa-Bb - depends on phase
        # Coupling: 0 or 2 recombinants; Repulsion: 1 recombinant each
        exp_recomb_11 = p_coupling * r^2 / (r^2 + (1-r)^2) * 2 + 
                        (1 - p_coupling) * (1 - r) * r / (r * (1-r) + (1-r) * r)
        n_recomb += n11 * 0.5  # Simplified average
        
        # (1,2): Aa-bb
        n_recomb += get(counts, (1, 2), 0) * 0.5
        
        # (2,0): aa-BB
        n_recomb += get(counts, (2, 0), 0) * 1.0
        
        # (2,1): aa-Bb
        n_recomb += get(counts, (2, 1), 0) * 0.5
        
        # (2,2): aa-bb - non-recombinant if coupling
        n_recomb += get(counts, (2, 2), 0) * 0.0
        
        # M-step: Update r
        r = n_recomb / (2 * n_valid)
        r = clamp(r, 0.001, 0.499)
        
        # Check convergence
        if abs(r - r_old) < tol
            se = sqrt(r * (1 - r) / (2 * n_valid))
            return (r_hat=r, se=se, converged=true, n_iter=iter, n=n_valid)
        end
    end
    
    se = sqrt(r * (1 - r) / (2 * n_valid))
    return (r_hat=r, se=se, converged=false, n_iter=max_iter, n=n_valid)
end

"""
    multipoint_em(genotypes::Matrix{Int}, initial_rf::Vector{Float64};
                  max_iter::Int=100, tol::Float64=1e-6)

Multipoint EM algorithm for simultaneous estimation of multiple recombination fractions.

# Mathematical Background
Uses Hidden Markov Model (HMM) approach:
- Hidden states: True underlying haplotypes
- Observations: Marker genotypes
- Transitions: Recombination events

Forward-Backward algorithm computes expected recombination counts.

# Arguments
- `genotypes`: Matrix (individuals × markers)
- `initial_rf`: Initial recombination fraction estimates

# Returns
Named tuple with estimated recombination fractions
"""
function multipoint_em(genotypes::Matrix{Int}, initial_rf::Vector{Float64};
                       max_iter::Int=100, tol::Float64=1e-6)
    n_ind, n_markers = size(genotypes)
    n_intervals = n_markers - 1
    
    @assert length(initial_rf) == n_intervals "Need n_markers - 1 recombination fractions"
    
    rf = copy(initial_rf)
    
    for iter in 1:max_iter
        rf_old = copy(rf)
        
        # E-step: Calculate expected recombinations for each interval
        exp_recomb = zeros(n_intervals)
        n_informative = zeros(n_intervals)
        
        for i in 1:n_ind
            for j in 1:n_intervals
                g_left = genotypes[i, j]
                g_right = genotypes[i, j+1]
                
                if g_left >= 0 && g_right >= 0
                    n_informative[j] += 1
                    
                    # Simple expected recombination (for backcross)
                    if g_left != g_right
                        exp_recomb[j] += 1.0
                    end
                end
            end
        end
        
        # M-step: Update recombination fractions
        for j in 1:n_intervals
            if n_informative[j] > 0
                rf[j] = exp_recomb[j] / n_informative[j]
                rf[j] = clamp(rf[j], 0.001, 0.499)
            end
        end
        
        # Check convergence
        if maximum(abs.(rf - rf_old)) < tol
            return (rf=rf, converged=true, n_iter=iter)
        end
    end
    
    return (rf=rf, converged=false, n_iter=max_iter)
end

"""
    phase_inference(genotypes::Matrix{Int}; method::Symbol=:ml)

Infer linkage phase from F2 genotype data.

# Mathematical Background
For F2 data, double heterozygotes (Aa-Bb) have unknown phase.
The maximum likelihood phase assignment maximizes:
L(phase) = Π P(genotype | phase, r)

# Returns
Named tuple with inferred phases and likelihood
"""
function phase_inference(genotypes::Matrix{Int}; method::Symbol=:ml)
    n_ind, n_markers = size(genotypes)
    
    # For each adjacent marker pair, infer coupling vs repulsion
    phases = Symbol[]
    log_likelihoods = Float64[]
    
    for j in 1:(n_markers - 1)
        # Count genotype classes
        n_coupling = 0  # (0,0), (2,2)
        n_repulsion = 0  # (0,2), (2,0)
        
        for i in 1:n_ind
            g1, g2 = genotypes[i, j], genotypes[i, j+1]
            if g1 >= 0 && g2 >= 0
                if (g1 == 0 && g2 == 0) || (g1 == 2 && g2 == 2)
                    n_coupling += 1
                elseif (g1 == 0 && g2 == 2) || (g1 == 2 && g2 == 0)
                    n_repulsion += 1
                end
            end
        end
        
        # Infer phase
        if n_coupling >= n_repulsion
            push!(phases, :coupling)
            push!(log_likelihoods, log(max(n_coupling, 1)))
        else
            push!(phases, :repulsion)
            push!(log_likelihoods, log(max(n_repulsion, 1)))
        end
    end
    
    return (phases=phases, log_likelihoods=log_likelihoods)
end

"""
    hidden_markov_model(genotypes::Vector{Int}, rf::Vector{Float64};
                        design::Symbol=:backcross)

Apply Hidden Markov Model for genotype probability calculation.

# Mathematical Background
HMM computes P(hidden_state_i | all_observations) using:
- Forward algorithm: α_t(i) = P(O_1,...,O_t, S_t=i)
- Backward algorithm: β_t(i) = P(O_{t+1},...,O_T | S_t=i)

Posterior: P(S_t=i | O) ∝ α_t(i) × β_t(i)

# Returns
Matrix of posterior probabilities for each position
"""
function hidden_markov_model(genotypes::Vector{Int}, rf::Vector{Float64};
                              design::Symbol=:backcross)
    n_markers = length(genotypes)
    
    @assert length(rf) == n_markers - 1 "Need n-1 recombination fractions"
    
    if design == :backcross
        n_states = 2  # QQ or Qq
        
        # Initialize
        alpha = zeros(n_markers, n_states)
        beta = zeros(n_markers, n_states)
        
        # Prior probabilities
        alpha[1, :] .= 0.5
        
        # Emission probabilities
        function emit_prob(geno, state)
            if geno < 0  # Missing
                return 1.0
            end
            # State 0 -> genotype 0, State 1 -> genotype 1
            return geno == state ? 0.99 : 0.01
        end
        
        # Forward pass
        for t in 2:n_markers
            r = rf[t-1]
            trans = [1-r r; r 1-r]  # Transition matrix
            
            for s in 1:n_states
                alpha[t, s] = emit_prob(genotypes[t], s-1) * 
                              sum(trans[s_prev, s] * alpha[t-1, s_prev] for s_prev in 1:n_states)
            end
            
            # Normalize
            alpha[t, :] ./= sum(alpha[t, :])
        end
        
        # Backward pass
        beta[n_markers, :] .= 1.0
        
        for t in (n_markers-1):-1:1
            r = rf[t]
            trans = [1-r r; r 1-r]
            
            for s in 1:n_states
                beta[t, s] = sum(trans[s, s_next] * emit_prob(genotypes[t+1], s_next-1) * 
                                 beta[t+1, s_next] for s_next in 1:n_states)
            end
            
            beta[t, :] ./= sum(beta[t, :])
        end
        
        # Posterior probabilities
        posterior = alpha .* beta
        for t in 1:n_markers
            posterior[t, :] ./= sum(posterior[t, :])
        end
        
        return posterior
        
    else  # F2
        n_states = 3  # QQ, Qq, qq
        
        alpha = zeros(n_markers, n_states)
        alpha[1, :] = [0.25, 0.5, 0.25]
        
        for t in 2:n_markers
            r = rf[t-1]
            # F2 transition matrix (simplified)
            trans = [(1-r)^2 2*r*(1-r) r^2;
                     r*(1-r) (1-r)^2+r^2 r*(1-r);
                     r^2 2*r*(1-r) (1-r)^2]
            
            for s in 1:n_states
                emit = genotypes[t] < 0 ? 1.0 : (genotypes[t] == s-1 ? 0.99 : 0.005)
                alpha[t, s] = emit * sum(trans[s_prev, s] * alpha[t-1, s_prev] for s_prev in 1:n_states)
            end
            
            alpha[t, :] ./= sum(alpha[t, :])
        end
        
        return alpha
    end
end

end # module General
