# =============================================================================
# Linkage Analysis Module - Main Entry Point
# Chapters 3-7: Linkage Analysis and Map Construction
# =============================================================================

module Linkage

# Include all submodules
include("Basic.jl")
include("MapConstruction.jl")
include("General.jl")

# Re-export from submodules
using .Basic
using .MapConstruction
using .General

export 
    # Map Functions (Chapter 3)
    haldane, kosambi, carter_falconer, morgan,
    inverse_haldane, inverse_kosambi, inverse_carter_falconer,
    
    # Segregation Testing
    test_mendelian_segregation, test_segregation_ratio,
    
    # Two-point Analysis
    count_recombinants, estimate_recombination_mle, 
    lod_score_two_point, lod_threshold, lod_profile,
    
    # Three-point Analysis
    three_point_order, double_crossover_frequency,
    
    # Multipoint Analysis
    multipoint_likelihood,
    
    # Map Construction
    calculate_pairwise_rf, identify_linkage_groups,
    order_markers_seriation, ripple_order,
    build_genetic_map,
    
    # General EM Methods
    estimate_rf_em, multipoint_em, phase_inference, hidden_markov_model

end # module Linkage
