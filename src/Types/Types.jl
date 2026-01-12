module Types

using DataFrames
using LinearAlgebra

# Export all types
export 
    # Abstract types
    AbstractPopulation, AbstractMarker, AbstractMap, AbstractModel,
    
    # Concrete types
    Allele, Genotype,
    Marker, GeneticMap,
    Individual, Population,
    TraitData,
    QTLModel, AdditiveModel, DominanceModel, EpistaticModel

# Include type definitions
include("GeneticsTypes.jl")
include("PopulationTypes.jl")
include("MapTypes.jl")
include("ModelTypes.jl")

end # module Types
