# =============================================================================
# QuantitativeGenetics.jl - Main Module
# Statistical Genetics of Quantitative Traits: Linkage, Maps and QTL
# Reference: Wu, Ma & Casella (2007)
# =============================================================================

"""
    QuantitativeGenetics

A comprehensive Julia package for statistical genetics of quantitative traits,
implementing all methods from Wu, Ma & Casella (2007) "Statistical Genetics of 
Quantitative Traits: Linkage, Maps and QTL".

# Features
- **Chapter 1**: Population genetics, genetic models, heritability, gene number estimation
- **Chapter 2**: Statistical foundations (distributions, likelihood, EM algorithm)
- **Chapters 3-7**: Linkage analysis and map construction
- **Chapters 8-11**: QTL mapping (regression and maximum likelihood)
- **Chapter 12**: Threshold and precision analysis (permutation, bootstrap)
- **Chapter 13**: Composite interval mapping
- **Chapter 14**: QTL mapping in outbred pedigrees

# Quick Start
```julia
using QuantitativeGenetics

# Calculate allele frequencies
freqs = calculate_allele_frequencies(genotype_matrix)

# Hardy-Weinberg test
result = hardy_weinberg_test(25, 50, 25)

# QTL mapping scan
scan = haley_knott_scan(phenotypes, genotypes, map_positions)
```

# Submodules
- `Genetics`: Population genetics and genetic models
- `Stats`: Statistical methods
- `Linkage`: Linkage analysis and map construction
- `QTL`: QTL mapping methods
- `Utils`: Utility functions
- `Algorithms`: Core algorithms (EM, optimization)
"""
module QuantitativeGenetics

# =============================================================================
# Standard Library and Dependencies
# =============================================================================
using LinearAlgebra
using Statistics
using Random
using Distributions
using SpecialFunctions

# =============================================================================
# Package Constants
# =============================================================================
include("Constants.jl")
using .Constants

# =============================================================================
# Core Types
# =============================================================================
include("Types/Types.jl")
using .Types

# =============================================================================
# Utility Functions
# =============================================================================
include("Utils/Utils.jl")
using .Utils

# =============================================================================
# Core Submodules
# =============================================================================

# Chapter 1: Basic Genetics
include("Genetics/Genetics.jl")
using .Genetics

# Chapter 2: Statistical Methods
include("Stats/Stats.jl")
using .Stats

# Chapters 3-7: Linkage Analysis
include("Linkage/Linkage.jl")
using .Linkage

# Chapters 8-14: QTL Mapping
include("QTL/QTL.jl")
using .QTL

# =============================================================================
# Export All Public Functions
# =============================================================================

# Constants
export MIN_PROB, MAX_ITER, CONVERGENCE_TOL

# Types
export Allele, Genotype, Marker, GeneticMap, TraitData, Individual, Population
export QTLModel, AdditiveModel, DominanceModel, EpistaticModel, CompositeModel
export is_homozygous, is_heterozygous, chromosome_map

# Genetics (Chapter 1)
export calculate_allele_frequencies, calculate_genotype_frequencies
export hardy_weinberg_expected, hardy_weinberg_chisq, hardy_weinberg_exact
export hardy_weinberg_test, inbreeding_coefficient
export effective_number_of_alleles, heterozygosity_expected, heterozygosity_observed
export fixation_index, nei_genetic_distance
export genotypic_value, additive_effect, dominance_effect
export breeding_value, dominance_deviation
export backcross_genotype_frequencies, f2_genotype_frequencies
export backcross_mean, f2_mean
export partition_genetic_variance, backcross_genetic_variance, f2_genetic_variance
export epistatic_genotypic_value, epistatic_variance_components
export genetic_covariance_relatives
export broad_sense_heritability, narrow_sense_heritability
export estimate_heritability_anova, estimate_heritability_regression
export estimate_heritability_ml, realized_heritability
export selection_response, selection_differential, selection_intensity
export castle_wright_estimator, castle_wright_with_dominance
export lande_estimator, zeng_estimator
export effective_factors, bootstrap_gene_number

# Statistics (Chapter 2)
export log_likelihood_binomial, log_likelihood_multinomial
export likelihood_ratio_test, chi_square_test
export aic, bic

# Linkage (Chapters 3-7)
export haldane, kosambi, carter_falconer, morgan
export inverse_haldane, inverse_kosambi, inverse_carter_falconer
export test_mendelian_segregation, test_segregation_ratio
export count_recombinants, estimate_recombination_mle
export lod_score_two_point, lod_threshold, lod_profile
export three_point_order, double_crossover_frequency
export multipoint_likelihood
export calculate_pairwise_rf, identify_linkage_groups
export order_markers_seriation, ripple_order, build_genetic_map
export estimate_rf_em, multipoint_em, phase_inference, hidden_markov_model

# QTL Mapping (Chapters 8-14)
export single_marker_analysis, simple_marker_regression
export calculate_conditional_probabilities
export haley_knott_regression, haley_knott_scan
export interval_mapping_em, em_qtl_backcross, em_qtl_f2
export lod_score, lod_support_interval
export permutation_threshold, bootstrap_qtl_position, bootstrap_qtl_effect
export power_analysis, lod_drop_interval
export composite_interval_mapping, cim_scan
export forward_cofactor_selection, backward_cofactor_selection, stepwise_cofactor_selection
export build_pedigree, calculate_kinship_matrix, calculate_ibd_matrix
export haseman_elston_regression, variance_component_analysis
export mixed_model_qtl, animal_model

# Utils
export logit, inv_logit, safe_log, safe_exp, normalize_probs, check_convergence
export read_map_file, read_phenotype_file, read_genotype_file
export write_qtl_results, write_map_file
export validate_genotypes, validate_phenotypes

end # module QuantitativeGenetics
