# =============================================================================
# Population Genetics Module
# Chapter 1: Basic Genetics - Population Properties of Genes
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

using Distributions
using Statistics
using SpecialFunctions

export calculate_allele_frequencies, calculate_genotype_frequencies,
       hardy_weinberg_expected, hardy_weinberg_chisq, hardy_weinberg_exact,
       hardy_weinberg_test, inbreeding_coefficient,
       effective_number_of_alleles, heterozygosity_expected, heterozygosity_observed,
       fixation_index, nei_genetic_distance

# =============================================================================
# Section 1.1: Allele and Genotype Frequencies
# =============================================================================

"""
    calculate_allele_frequencies(genotypes::AbstractMatrix{Int}; missing_value::Int=-1)

Calculate allele frequencies for biallelic markers from genotype matrix.

# Arguments
- `genotypes`: Matrix where rows are individuals, columns are markers
  - Coding: 0 = homozygote AA, 1 = heterozygote Aa, 2 = homozygote aa
- `missing_value`: Value indicating missing data (default: -1)

# Returns
- Vector of frequencies for the 'a' allele at each marker

# Mathematical Background
For a biallelic locus with alleles A and a:
- p = frequency of A allele
- q = frequency of a allele = 1 - p

The frequency q is estimated as:
    q̂ = (2 × n_aa + n_Aa) / (2 × N)

where n_aa, n_Aa are counts and N is total sample size.

# Example
```julia
geno = [0 1; 1 2; 2 0]  # 3 individuals, 2 markers
freqs = calculate_allele_frequencies(geno)
```
"""
function calculate_allele_frequencies(genotypes::AbstractMatrix{Int}; missing_value::Int=-1)
    n_ind, n_markers = size(genotypes)
    freqs = zeros(Float64, n_markers)
    
    for j in 1:n_markers
        allele_count = 0
        total_alleles = 0
        
        for i in 1:n_ind
            g = genotypes[i, j]
            if g != missing_value
                # g represents count of 'a' alleles (0, 1, or 2)
                allele_count += g
                total_alleles += 2
            end
        end
        
        freqs[j] = total_alleles > 0 ? allele_count / total_alleles : 0.0
    end
    
    return freqs
end

"""
    calculate_genotype_frequencies(genotypes::AbstractVector{Int}; missing_value::Int=-1)

Calculate genotype frequencies (AA, Aa, aa) from a vector of genotypes at a single locus.

# Returns
Named tuple with frequencies: (AA=p_AA, Aa=p_Aa, aa=p_aa)
"""
function calculate_genotype_frequencies(genotypes::AbstractVector{Int}; missing_value::Int=-1)
    valid = filter(g -> g != missing_value, genotypes)
    n = length(valid)
    
    if n == 0
        return (AA=0.0, Aa=0.0, aa=0.0)
    end
    
    n_AA = count(g -> g == 0, valid)
    n_Aa = count(g -> g == 1, valid)
    n_aa = count(g -> g == 2, valid)
    
    return (AA=n_AA/n, Aa=n_Aa/n, aa=n_aa/n)
end

# =============================================================================
# Section 1.2: Hardy-Weinberg Equilibrium
# =============================================================================

"""
    hardy_weinberg_expected(n_AA::Int, n_Aa::Int, n_aa::Int)

Calculate expected genotype counts under Hardy-Weinberg Equilibrium.

# Mathematical Background
Under HWE, if p is the frequency of allele A:
- Expected freq(AA) = p²
- Expected freq(Aa) = 2pq  
- Expected freq(aa) = q²

where q = 1 - p

# Returns
Named tuple: (exp_AA, exp_Aa, exp_aa)
"""
function hardy_weinberg_expected(n_AA::Int, n_Aa::Int, n_aa::Int)
    n = n_AA + n_Aa + n_aa
    
    if n == 0
        return (exp_AA=0.0, exp_Aa=0.0, exp_aa=0.0)
    end
    
    # Estimate allele frequency p (frequency of A)
    p = (2 * n_AA + n_Aa) / (2 * n)
    q = 1.0 - p
    
    # Expected counts under HWE
    exp_AA = n * p^2
    exp_Aa = n * 2 * p * q
    exp_aa = n * q^2
    
    return (exp_AA=exp_AA, exp_Aa=exp_Aa, exp_aa=exp_aa)
end

"""
    hardy_weinberg_chisq(n_AA::Int, n_Aa::Int, n_aa::Int)

Perform Pearson's Chi-square test for Hardy-Weinberg Equilibrium.

# Mathematical Background
Test statistic: χ² = Σ (O - E)² / E

Under H₀ (HWE), χ² ~ χ²(1) distribution.

# Returns
Named tuple: (statistic, p_value, expected)
"""
function hardy_weinberg_chisq(n_AA::Int, n_Aa::Int, n_aa::Int)
    exp = hardy_weinberg_expected(n_AA, n_Aa, n_aa)
    
    observed = [n_AA, n_Aa, n_aa]
    expected = [exp.exp_AA, exp.exp_Aa, exp.exp_aa]
    
    # Calculate chi-square statistic
    chisq = 0.0
    for i in 1:3
        if expected[i] > 0
            chisq += (observed[i] - expected[i])^2 / expected[i]
        end
    end
    
    # Degrees of freedom = 1 for biallelic HWE test
    # (3 genotype classes - 1 parameter estimated - 1)
    p_value = ccdf(Chisq(1), chisq)
    
    return (statistic=chisq, p_value=p_value, expected=exp)
end

"""
    hardy_weinberg_exact(n_AA::Int, n_Aa::Int, n_aa::Int)

Perform exact test for Hardy-Weinberg Equilibrium (Haldane's exact test).

This test is preferred for small sample sizes where chi-square approximation
may not hold.

# Mathematical Background
Uses the exact probability under multinomial distribution:

P(n_Aa | n_A, n_a) = n! / (n_AA! n_Aa! n_aa!) × 
                      (n_A! n_a!) / ((2n)!) × 2^n_Aa

The p-value is the sum of probabilities of all outcomes as extreme
or more extreme than observed.

# Returns
Named tuple: (p_value, heterozygote_prob)
"""
function hardy_weinberg_exact(n_AA::Int, n_Aa::Int, n_aa::Int)
    n = n_AA + n_Aa + n_aa
    
    if n == 0
        return (p_value=1.0, heterozygote_prob=0.0)
    end
    
    # Total counts of each allele
    n_A = 2 * n_AA + n_Aa
    n_a = 2 * n_aa + n_Aa
    
    # Calculate probability of observed configuration
    function calc_prob(nAA::Int, nAa::Int, naa::Int)
        # Use log factorials for numerical stability
        log_prob = logfactorial(n) - logfactorial(nAA) - logfactorial(nAa) - logfactorial(naa)
        log_prob += logfactorial(n_A) + logfactorial(n_a) - logfactorial(2*n)
        log_prob += nAa * log(2)
        return exp(log_prob)
    end
    
    obs_prob = calc_prob(n_AA, n_Aa, n_aa)
    
    # Sum probabilities of configurations as or more extreme
    p_value = 0.0
    
    # Iterate through all possible heterozygote counts
    # n_Aa must have same parity as n_A (both even or both odd)
    for het in 0:2:min(n_A, n_a)
        # Given het heterozygotes, calculate homozygote counts
        test_AA = (n_A - het) ÷ 2
        test_aa = (n_a - het) ÷ 2
        
        if test_AA >= 0 && test_aa >= 0 && test_AA + het + test_aa == n
            prob = calc_prob(test_AA, het, test_aa)
            if prob <= obs_prob + 1e-10  # Include outcomes as extreme or more
                p_value += prob
            end
        end
    end
    
    # Also try odd heterozygote counts if applicable
    for het in 1:2:min(n_A, n_a)
        test_AA = (n_A - het) ÷ 2
        test_aa = (n_a - het) ÷ 2
        
        if (n_A - het) % 2 == 0 && (n_a - het) % 2 == 0
            if test_AA >= 0 && test_aa >= 0 && test_AA + het + test_aa == n
                prob = calc_prob(test_AA, het, test_aa)
                if prob <= obs_prob + 1e-10
                    p_value += prob
                end
            end
        end
    end
    
    return (p_value=min(p_value, 1.0), heterozygote_prob=obs_prob)
end

"""
    hardy_weinberg_test(n_AA::Int, n_Aa::Int, n_aa::Int; method::Symbol=:auto)

Unified interface for Hardy-Weinberg Equilibrium testing.

# Arguments
- `method`: One of :chisq, :exact, or :auto
  - :auto uses exact test for n < 100, chi-square otherwise

# Returns
Named tuple with test results
"""
function hardy_weinberg_test(n_AA::Int, n_Aa::Int, n_aa::Int; method::Symbol=:auto)
    n = n_AA + n_Aa + n_aa
    
    if method == :auto
        method = n < 100 ? :exact : :chisq
    end
    
    if method == :exact
        return hardy_weinberg_exact(n_AA, n_Aa, n_aa)
    else
        return hardy_weinberg_chisq(n_AA, n_Aa, n_aa)
    end
end

# =============================================================================
# Section 1.3: Inbreeding and Population Structure
# =============================================================================

"""
    inbreeding_coefficient(n_AA::Int, n_Aa::Int, n_aa::Int)

Calculate Wright's inbreeding coefficient F.

# Mathematical Background
F = 1 - (observed heterozygosity / expected heterozygosity)
F = 1 - H_o / H_e

where:
- H_o = observed heterozygote frequency
- H_e = expected heterozygote frequency under HWE = 2pq

F ranges from -1 to 1:
- F > 0: excess homozygotes (inbreeding)
- F < 0: excess heterozygotes (outbreeding/selection for heterozygotes)
- F = 0: Hardy-Weinberg equilibrium

# Returns
Inbreeding coefficient F
"""
function inbreeding_coefficient(n_AA::Int, n_Aa::Int, n_aa::Int)
    n = n_AA + n_Aa + n_aa
    
    if n == 0
        return 0.0
    end
    
    # Observed heterozygosity
    H_obs = n_Aa / n
    
    # Expected heterozygosity under HWE
    p = (2 * n_AA + n_Aa) / (2 * n)
    q = 1.0 - p
    H_exp = 2 * p * q
    
    if H_exp ≈ 0.0
        return 0.0  # Monomorphic locus
    end
    
    F = 1.0 - (H_obs / H_exp)
    return F
end

"""
    effective_number_of_alleles(freqs::Vector{Float64})

Calculate effective number of alleles (Ae) at a locus.

# Mathematical Background
Ae = 1 / Σ pᵢ²

This is the reciprocal of expected homozygosity. For a biallelic locus
with equal frequencies (p = q = 0.5), Ae = 2.

# Returns
Effective number of alleles
"""
function effective_number_of_alleles(freqs::Vector{Float64})
    sum_sq = sum(freqs.^2)
    
    if sum_sq ≈ 0.0
        return 0.0
    end
    
    return 1.0 / sum_sq
end

"""
    heterozygosity_expected(freqs::Vector{Float64})

Calculate expected heterozygosity (gene diversity) at a locus.

# Mathematical Background
H_e = 1 - Σ pᵢ²

For biallelic case: H_e = 2pq

# Returns
Expected heterozygosity
"""
function heterozygosity_expected(freqs::Vector{Float64})
    return 1.0 - sum(freqs.^2)
end

"""
    heterozygosity_observed(genotypes::AbstractVector{Int}; missing_value::Int=-1)

Calculate observed heterozygosity at a locus.

# Returns
Proportion of heterozygous individuals
"""
function heterozygosity_observed(genotypes::AbstractVector{Int}; missing_value::Int=-1)
    valid = filter(g -> g != missing_value, genotypes)
    n = length(valid)
    
    if n == 0
        return 0.0
    end
    
    n_het = count(g -> g == 1, valid)
    return n_het / n
end

"""
    fixation_index(H_obs::Float64, H_exp::Float64)

Calculate fixation index F_IS.

# Mathematical Background
F_IS = (H_exp - H_obs) / H_exp = 1 - H_obs/H_exp

Equivalent to inbreeding coefficient for a subpopulation.
"""
function fixation_index(H_obs::Float64, H_exp::Float64)
    if H_exp ≈ 0.0
        return 0.0
    end
    return (H_exp - H_obs) / H_exp
end

"""
    nei_genetic_distance(freqs1::Vector{Float64}, freqs2::Vector{Float64})

Calculate Nei's standard genetic distance between two populations.

# Mathematical Background
D = -ln(I)

where I is Nei's genetic identity:
I = Σ(p₁ᵢ × p₂ᵢ) / √(Σp₁ᵢ² × Σp₂ᵢ²)

# Returns
Nei's genetic distance D
"""
function nei_genetic_distance(freqs1::Vector{Float64}, freqs2::Vector{Float64})
    @assert length(freqs1) == length(freqs2) "Frequency vectors must have same length"
    
    J_xy = sum(freqs1 .* freqs2)
    J_x = sum(freqs1.^2)
    J_y = sum(freqs2.^2)
    
    denominator = sqrt(J_x * J_y)
    
    if denominator ≈ 0.0
        return Inf
    end
    
    I = J_xy / denominator
    
    if I <= 0.0
        return Inf
    end
    
    return -log(I)
end
