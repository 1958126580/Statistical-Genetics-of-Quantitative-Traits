# =============================================================================
# QTL Mapping Module - Main Entry Point
# Chapters 8-14: QTL Mapping Methods
# =============================================================================

module QTL

# Include all submodules
include("Regression.jl")
include("MLE.jl")
include("ThresholdPrecision.jl")
include("Composite.jl")
include("Outbred.jl")

# Re-export from submodules
using .Regression
using .MLE
using .ThresholdPrecision
using .Composite
using .Outbred

export 
    # Single Marker Analysis (Chapter 8)
    single_marker_analysis, simple_marker_regression,
    
    # Interval Mapping - Regression (Chapter 10)
    haley_knott_regression, haley_knott_scan,
    calculate_conditional_probabilities,
    
    # Interval Mapping - MLE (Chapter 11)
    interval_mapping_em, em_qtl_backcross, em_qtl_f2,
    lod_score, lod_support_interval,
    
    # Threshold and Precision (Chapter 12)
    permutation_threshold, bootstrap_qtl_position,
    bootstrap_qtl_effect, power_analysis, lod_drop_interval,
    
    # Composite Interval Mapping (Chapter 13)
    composite_interval_mapping, cim_scan,
    forward_cofactor_selection, backward_cofactor_selection,
    stepwise_cofactor_selection,
    
    # Outbred Pedigrees (Chapter 14)
    build_pedigree, calculate_kinship_matrix, calculate_ibd_matrix,
    haseman_elston_regression, variance_component_analysis,
    mixed_model_qtl, animal_model

end # module QTL
