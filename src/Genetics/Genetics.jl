# =============================================================================
# Genetics Module - Main Entry Point
# Chapter 1: Basic Genetics
# =============================================================================

module Genetics

using Distributions
using Statistics
using LinearAlgebra
using SpecialFunctions

# Include all source files
include("population_genetics.jl")
include("genetic_models.jl")
include("heritability.jl")
include("gene_number.jl")

export 
    # Population Genetics
    calculate_allele_frequencies, calculate_genotype_frequencies,
    hardy_weinberg_expected, hardy_weinberg_chisq, hardy_weinberg_exact,
    hardy_weinberg_test, inbreeding_coefficient,
    effective_number_of_alleles, heterozygosity_expected, heterozygosity_observed,
    fixation_index, nei_genetic_distance,
    
    # Genetic Models
    genotypic_value, additive_effect, dominance_effect,
    breeding_value, dominance_deviation,
    backcross_genotype_frequencies, f2_genotype_frequencies,
    backcross_mean, f2_mean,
    partition_genetic_variance, backcross_genetic_variance, f2_genetic_variance,
    epistatic_genotypic_value, epistatic_variance_components,
    genetic_covariance_relatives,
    
    # Heritability
    broad_sense_heritability, narrow_sense_heritability,
    estimate_heritability_anova, estimate_heritability_regression,
    estimate_heritability_ml, realized_heritability,
    selection_response, selection_differential, selection_intensity,
    
    # Gene Number Estimation
    castle_wright_estimator, castle_wright_with_dominance,
    lande_estimator, zeng_estimator,
    effective_factors, bootstrap_gene_number

end # module Genetics
