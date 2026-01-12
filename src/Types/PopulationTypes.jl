abstract type AbstractPopulation end

"""
    TraitData

Container for phenotypic data.
"""
struct TraitData
    name::String
    values::Vector{Union{Float64, Missing}}
end

"""
    Individual

Represents a single individual in a population.
"""
struct Individual
    id::String
    genotypes::Vector{Genotype}
    phenotypes::Dict{String, Union{Float64, Missing}}
end

"""
    Population{T}

Represents a population of individuals.
Optimized for column-based access (Matrix of genotypes).
"""
struct Population{T} <: AbstractPopulation
    name::String
    individuals::Vector{String} # IDs
    markers::Vector{String} # Marker Names
    genotypes::Matrix{T} # Rows = Individuals, Cols = Markers. T is usually Int or Genotype
    traits::Dict{String, Vector{Union{Float64, Missing}}} # Trait Name -> Values
    design::String # e.g., "F2", "BC", "RIL", "Outbred"
    
    function Population(name::String, ids::Vector{String}, markers::Vector{String}, 
                       genotypes::Matrix{T}, traits::Dict, design::String="Unknown") where T
        @assert size(genotypes, 1) == length(ids) "Genotype rows must match number of individuals"
        @assert size(genotypes, 2) == length(markers) "Genotype cols must match number of markers"
        new{T}(name, ids, markers, genotypes, traits, design)
    end
end

"""
    n_individuals(pop::Population)

Return number of individuals.
"""
n_individuals(pop::Population) = length(pop.individuals)

"""
    n_markers(pop::Population)

Return number of markers.
"""
n_markers(pop::Population) = length(pop.markers)

"""
    get_genotypes(pop::Population, marker_idx::Int)

Return genotypes for all individuals at a specific marker.
"""
get_genotypes(pop::Population, marker_idx::Int) = pop.genotypes[:, marker_idx]

"""
    get_phenotypes(pop::Population, trait_name::String)

Return phenotype values for a specific trait.
"""
get_phenotypes(pop::Population, trait_name::String) = pop.traits[trait_name]
