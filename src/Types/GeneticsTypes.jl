"""
    Allele

Representation of a genetic allele. Can be integer-coded, character-coded, or string-coded.
"""
struct Allele{T}
    id::T
end

Base.show(io::IO, a::Allele) = print(io, a.id)
Base.isequal(a1::Allele, a2::Allele) = isequal(a1.id, a2.id)

"""
    Genotype{T}

Representation of a genotype at a specific locus.
Contains a pair of alleles.
"""
struct Genotype{T}
    allele1::Allele{T}
    allele2::Allele{T}
    
    function Genotype(a1::T, a2::T) where T
        # Enforce consistent ordering for unphased genotypes if needed, 
        # but for general purposes we might keep them distinct if phased.
        # Here we assume unphased for storage unless specified.
        # For simplicity, we just store them.
        new{T}(Allele(a1), Allele(a2))
    end
end

Base.show(io::IO, g::Genotype) = print(io, "\$(g.allele1)/\$(g.allele2)")

"""
    is_homozygous(g::Genotype)

Returns true if the genotype is homozygous.
"""
is_homozygous(g::Genotype) = isequal(g.allele1, g.allele2)

"""
    is_heterozygous(g::Genotype)

Returns true if the genotype is heterozygous.
"""
is_heterozygous(g::Genotype) = !is_homozygous(g)
