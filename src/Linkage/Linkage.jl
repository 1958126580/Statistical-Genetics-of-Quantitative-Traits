# =============================================================================
# Linkage Analysis Module - Main Entry Point
# Chapters 3-7: Linkage Analysis and Map Construction
# =============================================================================

module Linkage

# Include all submodules
include("Basic.jl")
include("MapConstruction.jl")

# Re-export from submodules
using .Basic
using .MapConstruction

export 
    # Map Functions (Chapter 3)
    haldane, kosambi, carter_falconer, morgan,
    inverse_haldane, inverse_kosambi, inverse_carter_falconer,
    
    # Segregation Testing
    test_mendelian_segregation, test_segregation_ratio,
    
    # Two-point Analysis
    estimate_recombination_mle, lod_score_two_point,
    count_recombinants, lod_threshold, lod_profile,
    
    # Three-point Analysis
    three_point_order, double_crossover_frequency,
    
    # Multipoint Analysis
    multipoint_likelihood,
    
    # Map Construction
    calculate_pairwise_rf, identify_linkage_groups,
    order_markers_seriation, ripple_order,
    build_genetic_map

end # module Linkage
