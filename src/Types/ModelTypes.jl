abstract type AbstractModel end

"""
    QTLModel

Base type for Genetic Models.
"""
abstract type QTLModel <: AbstractModel end

"""
    AdditiveModel

Model with only additive effects.
y = μ + a*x + e
"""
struct AdditiveModel <: QTLModel
    mu::Float64
    a::Float64
end

"""
    DominanceModel

Model with additive and dominance effects.
y = μ + a*x_a + d*x_d + e
"""
struct DominanceModel <: QTLModel
    mu::Float64
    a::Float64
    d::Float64
end

"""
    EpistaticModel

Model with additive, dominance, and epistatic interactions.
"""
struct EpistaticModel <: QTLModel
    mu::Float64
    a1::Float64
    a2::Float64
    d1::Float64
    d2::Float64
    i_aa::Float64
    i_ad::Float64
    i_da::Float64
    i_dd::Float64
end

"""
    CompositeModel

Model for Composite Interval Mapping (CIM).
y = μ + b*x + sum(beta*cofactors) + e
"""
struct CompositeModel <: QTLModel
    model::QTLModel
    cofactors::Vector{Int} # Indices of markers used as cofactors
    cofactor_effects::Vector{Float64}
end
