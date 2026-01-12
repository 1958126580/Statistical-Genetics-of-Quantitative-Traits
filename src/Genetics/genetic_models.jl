# =============================================================================
# Quantitative Genetic Models Module
# Chapter 1: Basic Genetics - General Quantitative Genetic Model
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

using Statistics
using LinearAlgebra

export genotypic_value, additive_effect, dominance_effect,
       partition_genetic_variance, breeding_value,
       genetic_covariance_relatives

# =============================================================================
# Section 1.3: A General Quantitative Genetic Model
# =============================================================================

"""
    genotypic_value(genotype::Int, μ::Float64, a::Float64, d::Float64)

Calculate the genotypic value for a single QTL.

# Arguments
- `genotype`: 0 (QQ), 1 (Qq), or 2 (qq)
- `μ`: Population mean (midpoint between homozygotes)
- `a`: Additive effect (half the difference between homozygotes)
- `d`: Dominance deviation (deviation of heterozygote from midpoint)

# Mathematical Background
For a biallelic QTL with alleles Q and q:
- Genotypic value of QQ = μ + a
- Genotypic value of Qq = μ + d  
- Genotypic value of qq = μ - a

The additive effect 'a' represents the average effect of allele substitution.
The dominance deviation 'd' represents non-additive gene action.

# Dominance Types
- d = 0: No dominance (additive gene action)
- d = a: Complete dominance of Q
- d = -a: Complete dominance of q
- |d| > |a|: Overdominance

# Example
```julia
# QTL with additive effect 5 and partial dominance
G_QQ = genotypic_value(0, 100.0, 5.0, 2.0)  # = 105
G_Qq = genotypic_value(1, 100.0, 5.0, 2.0)  # = 102
G_qq = genotypic_value(2, 100.0, 5.0, 2.0)  # = 95
```
"""
function genotypic_value(genotype::Int, μ::Float64, a::Float64, d::Float64)
    if genotype == 0      # QQ (homozygote for increasing allele)
        return μ + a
    elseif genotype == 1  # Qq (heterozygote)
        return μ + d
    elseif genotype == 2  # qq (homozygote for decreasing allele)
        return μ - a
    else
        error("Invalid genotype: must be 0, 1, or 2")
    end
end

"""
    additive_effect(G_QQ::Float64, G_qq::Float64)

Calculate the additive genetic effect from homozygote genotypic values.

# Mathematical Background
a = (G_QQ - G_qq) / 2

# Returns
Additive effect 'a'
"""
function additive_effect(G_QQ::Float64, G_qq::Float64)
    return (G_QQ - G_qq) / 2.0
end

"""
    dominance_effect(G_QQ::Float64, G_Qq::Float64, G_qq::Float64)

Calculate the dominance deviation from genotypic values.

# Mathematical Background
d = G_Qq - (G_QQ + G_qq) / 2

The dominance deviation is how much the heterozygote deviates 
from the midpoint of the two homozygotes.

# Returns
Dominance deviation 'd'
"""
function dominance_effect(G_QQ::Float64, G_Qq::Float64, G_qq::Float64)
    midpoint = (G_QQ + G_qq) / 2.0
    return G_Qq - midpoint
end

"""
    breeding_value(genotype::Int, p::Float64, a::Float64, d::Float64)

Calculate the breeding value (additive genetic value) for an individual.

# Arguments
- `genotype`: 0 (QQ), 1 (Qq), or 2 (qq)
- `p`: Frequency of Q allele
- `a`: Additive effect
- `d`: Dominance deviation

# Mathematical Background
The breeding value is twice the expected deviation of offspring 
from the population mean when the individual is mated randomly.

For genotype QQ: A = 2q[a + d(q - p)]
For genotype Qq: A = (q - p)[a + d(q - p)]
For genotype qq: A = -2p[a + d(q - p)]

where q = 1 - p

# Returns
Breeding value A
"""
function breeding_value(genotype::Int, p::Float64, a::Float64, d::Float64)
    q = 1.0 - p
    
    # Average effect of allele substitution
    α = a + d * (q - p)
    
    if genotype == 0      # QQ
        return 2.0 * q * α
    elseif genotype == 1  # Qq
        return (q - p) * α
    elseif genotype == 2  # qq
        return -2.0 * p * α
    else
        error("Invalid genotype: must be 0, 1, or 2")
    end
end

"""
    dominance_deviation(genotype::Int, p::Float64, a::Float64, d::Float64)

Calculate the dominance deviation for an individual's genotype.

# Mathematical Background
The dominance deviation D = G - μ - A
where G is genotypic value, μ is population mean, A is breeding value.

For genotype QQ: D = -2q²d
For genotype Qq: D = 2pqd
For genotype qq: D = -2p²d

# Returns
Dominance deviation D
"""
function dominance_deviation(genotype::Int, p::Float64, a::Float64, d::Float64)
    q = 1.0 - p
    
    if genotype == 0      # QQ
        return -2.0 * q^2 * d
    elseif genotype == 1  # Qq
        return 2.0 * p * q * d
    elseif genotype == 2  # qq
        return -2.0 * p^2 * d
    else
        error("Invalid genotype: must be 0, 1, or 2")
    end
end

# =============================================================================
# Section 1.4: Genetic Models for Backcross and F2 Designs
# =============================================================================

"""
    backcross_genotype_frequencies()

Return expected genotype frequencies for a backcross design.

# Background
In a backcross (F1 × Parent), the F1 is Qq and parent is either QQ or qq.
- Backcross to QQ: offspring are 1/2 QQ : 1/2 Qq
- Backcross to qq: offspring are 1/2 Qq : 1/2 qq

# Returns
Named tuple with genotype frequencies for each backcross type
"""
function backcross_genotype_frequencies()
    bc_to_QQ = (QQ=0.5, Qq=0.5, qq=0.0)
    bc_to_qq = (QQ=0.0, Qq=0.5, qq=0.5)
    return (BC1=bc_to_QQ, BC2=bc_to_qq)
end

"""
    f2_genotype_frequencies()

Return expected genotype frequencies for an F2 design.

# Background
In an F2 (F1 × F1), the expected frequency is 1:2:1
- 1/4 QQ : 1/2 Qq : 1/4 qq

# Returns
Named tuple with genotype frequencies
"""
function f2_genotype_frequencies()
    return (QQ=0.25, Qq=0.5, qq=0.25)
end

"""
    backcross_mean(μ::Float64, a::Float64, d::Float64; to_parent::Symbol=:QQ)

Calculate population mean for a backcross design.

# Arguments
- `to_parent`: :QQ for backcross to P1, :qq for backcross to P2

# Mathematical Background
BC to QQ: mean = μ + (a + d) / 2
BC to qq: mean = μ - (a - d) / 2
"""
function backcross_mean(μ::Float64, a::Float64, d::Float64; to_parent::Symbol=:QQ)
    if to_parent == :QQ
        return μ + (a + d) / 2.0
    elseif to_parent == :qq
        return μ - (a - d) / 2.0
    else
        error("to_parent must be :QQ or :qq")
    end
end

"""
    f2_mean(μ::Float64, a::Float64, d::Float64)

Calculate population mean for an F2 design.

# Mathematical Background
F2 mean = μ + d/2

Since frequencies are 1/4 QQ : 1/2 Qq : 1/4 qq:
mean = (1/4)(μ + a) + (1/2)(μ + d) + (1/4)(μ - a) = μ + d/2
"""
function f2_mean(μ::Float64, a::Float64, d::Float64)
    return μ + d / 2.0
end

# =============================================================================
# Section 1.5: Partition of Genetic Variance
# =============================================================================

"""
    partition_genetic_variance(p::Float64, a::Float64, d::Float64)

Partition total genetic variance into additive and dominance components.

# Arguments
- `p`: Frequency of Q allele in population
- `a`: Additive effect
- `d`: Dominance deviation

# Mathematical Background
Total genetic variance: V_G = V_A + V_D

Additive variance: V_A = 2pq[a + d(q-p)]² = 2pqα²
Dominance variance: V_D = (2pqd)²

where q = 1 - p and α = a + d(q - p) is the average effect of substitution.

# Returns
Named tuple: (Va=additive variance, Vd=dominance variance, Vg=total genetic variance)
"""
function partition_genetic_variance(p::Float64, a::Float64, d::Float64)
    q = 1.0 - p
    
    # Average effect of allele substitution
    α = a + d * (q - p)
    
    # Additive genetic variance
    Va = 2.0 * p * q * α^2
    
    # Dominance genetic variance
    Vd = (2.0 * p * q * d)^2
    
    # Total genetic variance
    Vg = Va + Vd
    
    return (Va=Va, Vd=Vd, Vg=Vg)
end

"""
    backcross_genetic_variance(a::Float64, d::Float64; to_parent::Symbol=:QQ)

Calculate genetic variance in a backcross population.

# Mathematical Background
For BC to QQ (1/2 QQ : 1/2 Qq):
V_G = (1/4)(a - d)²

For BC to qq (1/2 Qq : 1/2 qq):
V_G = (1/4)(a + d)²
"""
function backcross_genetic_variance(a::Float64, d::Float64; to_parent::Symbol=:QQ)
    if to_parent == :QQ
        return (a - d)^2 / 4.0
    elseif to_parent == :qq
        return (a + d)^2 / 4.0
    else
        error("to_parent must be :QQ or :qq")
    end
end

"""
    f2_genetic_variance(a::Float64, d::Float64)

Calculate genetic variance components in an F2 population.

# Mathematical Background
For F2 (1/4 QQ : 1/2 Qq : 1/4 qq):
V_A = a²/2
V_D = d²/4
V_G = V_A + V_D = a²/2 + d²/4
"""
function f2_genetic_variance(a::Float64, d::Float64)
    Va = a^2 / 2.0
    Vd = d^2 / 4.0
    Vg = Va + Vd
    return (Va=Va, Vd=Vd, Vg=Vg)
end

# =============================================================================
# Section 1.6: Epistatic Models (Two-locus interactions)
# =============================================================================

"""
    epistatic_genotypic_value(g1::Int, g2::Int, μ::Float64, 
                               a1::Float64, d1::Float64, 
                               a2::Float64, d2::Float64,
                               aa::Float64, ad::Float64, da::Float64, dd::Float64)

Calculate genotypic value for a two-locus epistatic model.

# Arguments
- `g1`, `g2`: Genotypes at locus 1 and 2 (0, 1, or 2)
- `μ`: Baseline mean
- `a1`, `d1`: Additive and dominance effects at locus 1
- `a2`, `d2`: Additive and dominance effects at locus 2
- `aa`: Additive × additive epistatic effect
- `ad`: Additive (locus 1) × dominance (locus 2) epistatic effect
- `da`: Dominance (locus 1) × additive (locus 2) epistatic effect
- `dd`: Dominance × dominance epistatic effect

# Mathematical Background
G = μ + a₁X₁ + d₁Z₁ + a₂X₂ + d₂Z₂ + aaX₁X₂ + adX₁Z₂ + daZ₁X₂ + ddZ₁Z₂

where:
- X = 1 for QQ, 0 for Qq, -1 for qq (additive coding)
- Z = 0 for QQ, 1 for Qq, 0 for qq (dominance coding)
"""
function epistatic_genotypic_value(g1::Int, g2::Int, μ::Float64,
                                    a1::Float64, d1::Float64,
                                    a2::Float64, d2::Float64,
                                    aa::Float64, ad::Float64, da::Float64, dd::Float64)
    # Additive coding: X
    X1 = g1 == 0 ? 1.0 : (g1 == 1 ? 0.0 : -1.0)
    X2 = g2 == 0 ? 1.0 : (g2 == 1 ? 0.0 : -1.0)
    
    # Dominance coding: Z
    Z1 = g1 == 1 ? 1.0 : 0.0
    Z2 = g2 == 1 ? 1.0 : 0.0
    
    # Full epistatic model
    G = μ + a1*X1 + d1*Z1 + a2*X2 + d2*Z2 + 
        aa*X1*X2 + ad*X1*Z2 + da*Z1*X2 + dd*Z1*Z2
    
    return G
end

"""
    epistatic_variance_components(p1::Float64, p2::Float64,
                                   a1::Float64, d1::Float64,
                                   a2::Float64, d2::Float64,
                                   aa::Float64, ad::Float64, da::Float64, dd::Float64)

Calculate variance components for a two-locus epistatic model.

# Mathematical Background (under linkage equilibrium)
V_A = V_A1 + V_A2  (sum of additive variances at each locus, modified by epistasis)
V_D = V_D1 + V_D2
V_AA, V_AD, V_DA, V_DD = epistatic variance components

# Returns
Named tuple with all variance components
"""
function epistatic_variance_components(p1::Float64, p2::Float64,
                                        a1::Float64, d1::Float64,
                                        a2::Float64, d2::Float64,
                                        aa::Float64, ad::Float64, da::Float64, dd::Float64)
    q1, q2 = 1.0 - p1, 1.0 - p2
    
    # Individual locus variances (modified for epistasis)
    # These are approximations assuming weak epistasis
    Va1 = 2.0 * p1 * q1 * a1^2
    Va2 = 2.0 * p2 * q2 * a2^2
    Vd1 = (2.0 * p1 * q1 * d1)^2
    Vd2 = (2.0 * p2 * q2 * d2)^2
    
    # Epistatic variance components
    Vaa = (2.0 * p1 * q1 * aa)^2 * (2.0 * p2 * q2)
    Vad = (2.0 * p1 * q1 * ad)^2 * (2.0 * p2 * q2)^2
    Vda = (2.0 * p1 * q1)^2 * (2.0 * p2 * q2 * da)^2
    Vdd = (2.0 * p1 * q1)^2 * (2.0 * p2 * q2)^2 * dd^2
    
    Va = Va1 + Va2
    Vd = Vd1 + Vd2
    Vi = Vaa + Vad + Vda + Vdd  # Total interaction variance
    Vg = Va + Vd + Vi
    
    return (Va=Va, Vd=Vd, Vaa=Vaa, Vad=Vad, Vda=Vda, Vdd=Vdd, Vi=Vi, Vg=Vg)
end

# =============================================================================
# Section 1.7: Genetic Covariance Between Relatives
# =============================================================================

"""
    genetic_covariance_relatives(relationship::Symbol, Va::Float64, Vd::Float64)

Calculate genetic covariance between relatives.

# Arguments
- `relationship`: One of :parent_offspring, :full_sibs, :half_sibs, :first_cousins
- `Va`: Additive genetic variance
- `Vd`: Dominance genetic variance

# Mathematical Background
Covariance = r × Va + u × Vd

where:
- r = coefficient of relationship (2 × kinship coefficient)
- u = probability of sharing both alleles IBD

Relationship       r      u
Parent-offspring   1/2    0
Full sibs          1/2    1/4
Half sibs          1/4    0
First cousins      1/8    0

# Returns
Genetic covariance between relatives
"""
function genetic_covariance_relatives(relationship::Symbol, Va::Float64, Vd::Float64)
    coef = Dict(
        :parent_offspring => (r=0.5, u=0.0),
        :full_sibs => (r=0.5, u=0.25),
        :half_sibs => (r=0.25, u=0.0),
        :first_cousins => (r=0.125, u=0.0),
        :identical_twins => (r=1.0, u=1.0),
        :uncle_nephew => (r=0.25, u=0.0),
        :double_first_cousins => (r=0.25, u=0.0625)
    )
    
    if !haskey(coef, relationship)
        error("Unknown relationship: $relationship")
    end
    
    c = coef[relationship]
    return c.r * Va + c.u * Vd
end
