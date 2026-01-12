abstract type AbstractMarker end
abstract type AbstractMap end

"""
    Marker{T}

A genetic marker with a name, position (in cM or bp), and reference alleles.
"""
struct Marker{T} <: AbstractMarker
    name::String
    chromosome::String
    position::Float64 # in centiMorgans (cM) usually
    alleles::Vector{Allele{T}}
end

"""
    GeneticMap

A collection of markers for a specific chromosome or the whole genome.
"""
struct GeneticMap <: AbstractMap
    markers::Vector{Marker}
    map_function::Function # Haldane or Kosambi
    
    function GeneticMap(markers::Vector{Marker}; map_function=identity)
        # Sort markers by position
        sorted_markers = sort(markers, by = m -> (m.chromosome, m.position))
        new(sorted_markers, map_function)
    end
end

Base.length(map::GeneticMap) = length(map.markers)
Base.getindex(map::GeneticMap, i::Int) = map.markers[i]

"""
    chromosome_map(map::GeneticMap, chrom::String)

Return a new GeneticMap containing only markers on the specified chromosome.
"""
function chromosome_map(map::GeneticMap, chrom::String)
    subset = filter(m -> m.chromosome == chrom, map.markers)
    return GeneticMap(subset, map_function=map.map_function)
end
