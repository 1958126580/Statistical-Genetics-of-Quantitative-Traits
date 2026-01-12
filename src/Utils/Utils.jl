# =============================================================================
# Utility Functions Module
# Shared utilities for QuantitativeGenetics.jl
# =============================================================================

module Utils

using CSV
using DataFrames
using Statistics

export 
    # Logic
    logit, inv_logit, check_convergence,
    # Math
    safe_log, safe_exp, normalize_probs,
    # IO
    read_map_file, read_phenotype_file, read_genotype_file,
    write_qtl_results, write_map_file,
    # Validation
    validate_genotypes, validate_phenotypes

using ..Constants

# =============================================================================
# Mathematical Functions
# =============================================================================

"""
    logit(p::Float64)

Logit transformation: log(p / (1-p))

# Mathematical Background
Maps probability (0,1) to real line (-∞, +∞)
"""
logit(p::Float64) = log(p / (1.0 - p))

"""
    inv_logit(x::Float64)

Inverse logit (logistic) function: 1 / (1 + exp(-x))

# Mathematical Background
Maps real line to probability (0,1)
"""
inv_logit(x::Float64) = 1.0 / (1.0 + exp(-x))

"""
    safe_log(x::Float64)

Logarithm bounded by MIN_PROB to avoid -Inf.

# Returns
log(max(x, MIN_PROB))
"""
safe_log(x::Float64) = log(max(x, Constants.MIN_PROB))

"""
    safe_exp(x::Float64; max_val::Float64=700.0)

Exponential bounded to avoid Inf.

# Returns
exp(min(x, max_val))
"""
safe_exp(x::Float64; max_val::Float64=700.0) = exp(min(x, max_val))

"""
    normalize_probs(probs::Vector{Float64})

Normalize a vector of probabilities to sum to 1.

# Returns
Normalized probability vector
"""
function normalize_probs(probs::Vector{Float64})
    total = sum(probs)
    if total ≈ 0.0
        return fill(1.0 / length(probs), length(probs))
    end
    return probs ./ total
end

"""
    check_convergence(old_val, new_val, tol)

Check if optimization has converged.

# Returns
true if |new_val - old_val| < tol
"""
check_convergence(old_val, new_val, tol) = abs(new_val - old_val) < tol

# =============================================================================
# File I/O Functions
# =============================================================================

"""
    read_map_file(path::String; format::Symbol=:csv)

Read genetic map from file.

# File Format (CSV)
```
marker,chromosome,position
M1,1,0.0
M2,1,5.5
M3,1,12.3
```

# Arguments
- `path`: Path to map file
- `format`: :csv or :tsv

# Returns
DataFrame with columns: marker, chromosome, position
"""
function read_map_file(path::String; format::Symbol=:csv)
    if !isfile(path)
        error("Map file not found: $path")
    end
    
    delim = format == :tsv ? '\t' : ','
    
    df = CSV.read(path, DataFrame; delim=delim)
    
    # Validate required columns
    required_cols = [:marker, :chromosome, :position]
    for col in required_cols
        if !(col in propertynames(df))
            # Try alternative names
            alt_names = Dict(
                :marker => [:Marker, :MARKER, :name, :Name, :ID, :id],
                :chromosome => [:chr, :Chr, :CHR, :chrom, :Chrom, :CHROM],
                :position => [:pos, :Pos, :POS, :cM, :cm, :CM]
            )
            
            found = false
            for alt in get(alt_names, col, Symbol[])
                if alt in propertynames(df)
                    rename!(df, alt => col)
                    found = true
                    break
                end
            end
            
            if !found
                error("Required column '$col' not found in map file")
            end
        end
    end
    
    # Sort by chromosome and position
    sort!(df, [:chromosome, :position])
    
    return df
end

"""
    read_phenotype_file(path::String; format::Symbol=:csv, 
                         id_col::Symbol=:id, trait_cols::Union{Vector{Symbol}, Nothing}=nothing)

Read phenotype data from file.

# File Format (CSV)
```
id,trait1,trait2
IND1,105.3,23.4
IND2,98.7,21.1
```

# Arguments
- `path`: Path to phenotype file
- `id_col`: Name of ID column
- `trait_cols`: Specific trait columns to read (nothing = all numeric)

# Returns
DataFrame with phenotype data
"""
function read_phenotype_file(path::String; format::Symbol=:csv,
                              id_col::Symbol=:id, 
                              trait_cols::Union{Vector{Symbol}, Nothing}=nothing)
    if !isfile(path)
        error("Phenotype file not found: $path")
    end
    
    delim = format == :tsv ? '\t' : ','
    
    df = CSV.read(path, DataFrame; delim=delim, missingstring=["NA", ".", ""])
    
    # Find ID column
    if !(id_col in propertynames(df))
        alt_ids = [:ID, :Id, :individual, :Individual, :sample, :Sample]
        found = false
        for alt in alt_ids
            if alt in propertynames(df)
                rename!(df, alt => id_col)
                found = true
                break
            end
        end
        if !found
            # Use row numbers as IDs
            df[!, id_col] = string.("IND", 1:nrow(df))
        end
    end
    
    # Convert missing to NaN for numeric columns
    for col in names(df)
        if eltype(df[!, col]) <: Union{Missing, Number}
            df[!, col] = coalesce.(df[!, col], NaN)
        end
    end
    
    return df
end

"""
    read_genotype_file(path::String; format::Symbol=:csv,
                        id_col::Symbol=:id, missing_code::Int=-1)

Read genotype data from file.

# File Format (CSV)
```
id,M1,M2,M3
IND1,0,1,2
IND2,1,0,1
```

Genotype coding: 0=AA, 1=Aa, 2=aa, -1=missing

# Returns
Named tuple: (ids, marker_names, genotypes)
"""
function read_genotype_file(path::String; format::Symbol=:csv,
                             id_col::Symbol=:id, missing_code::Int=-1)
    if !isfile(path)
        error("Genotype file not found: $path")
    end
    
    delim = format == :tsv ? '\t' : ','
    
    df = CSV.read(path, DataFrame; delim=delim, missingstring=["NA", ".", ""])
    
    # Extract IDs
    if id_col in propertynames(df)
        ids = string.(df[!, id_col])
        select!(df, Not(id_col))
    else
        ids = string.("IND", 1:nrow(df))
    end
    
    # Get marker names
    marker_names = string.(names(df))
    
    # Convert to integer matrix
    n_ind = nrow(df)
    n_markers = ncol(df)
    genotypes = fill(missing_code, n_ind, n_markers)
    
    for (j, col) in enumerate(names(df))
        for i in 1:n_ind
            val = df[i, col]
            if !ismissing(val) && !isnan(val)
                genotypes[i, j] = Int(val)
            end
        end
    end
    
    return (ids=ids, marker_names=marker_names, genotypes=genotypes)
end

"""
    write_qtl_results(path::String, results::NamedTuple; format::Symbol=:csv)

Write QTL analysis results to file.

# Arguments
- `path`: Output file path
- `results`: Results from QTL scan (must have positions, lod, effects)
"""
function write_qtl_results(path::String, results::NamedTuple; format::Symbol=:csv)
    n = length(results.positions)
    
    df = DataFrame(
        position = results.positions,
        lod = results.lod
    )
    
    # Add effects if available
    if haskey(results, :effects) && results.effects !== nothing
        if length(results.effects) == n
            # Extract additive effect
            additive = Float64[]
            for eff in results.effects
                if eff !== nothing && haskey(eff, :a)
                    push!(additive, eff.a)
                else
                    push!(additive, NaN)
                end
            end
            df[!, :additive_effect] = additive
        end
    end
    
    delim = format == :tsv ? '\t' : ','
    CSV.write(path, df; delim=delim)
    
    return path
end

"""
    write_map_file(path::String, markers::Vector{String}, 
                    chromosomes::Vector{Int}, positions::Vector{Float64})

Write genetic map to file.
"""
function write_map_file(path::String, markers::Vector{String},
                         chromosomes::Vector{Int}, positions::Vector{Float64})
    df = DataFrame(
        marker = markers,
        chromosome = chromosomes,
        position = positions
    )
    
    CSV.write(path, df)
    return path
end

# =============================================================================
# Validation Functions
# =============================================================================

"""
    validate_genotypes(genotypes::Matrix{Int}; 
                        valid_codes::Vector{Int}=[0, 1, 2],
                        missing_code::Int=-1)

Validate genotype data.

# Returns
Named tuple with validation results and summary statistics
"""
function validate_genotypes(genotypes::Matrix{Int};
                             valid_codes::Vector{Int}=[0, 1, 2],
                             missing_code::Int=-1)
    n_ind, n_markers = size(genotypes)
    
    all_valid_codes = vcat(valid_codes, missing_code)
    
    issues = String[]
    
    # Check for invalid codes
    invalid_count = 0
    for g in genotypes
        if !(g in all_valid_codes)
            invalid_count += 1
        end
    end
    
    if invalid_count > 0
        push!(issues, "Found $invalid_count invalid genotype codes")
    end
    
    # Calculate missing rate per marker
    missing_per_marker = [count(g -> g == missing_code, genotypes[:, j]) / n_ind 
                          for j in 1:n_markers]
    
    # Calculate missing rate per individual
    missing_per_ind = [count(g -> g == missing_code, genotypes[i, :]) / n_markers 
                       for i in 1:n_ind]
    
    # Markers with high missing rate
    high_missing_markers = findall(m -> m > 0.2, missing_per_marker)
    if !isempty(high_missing_markers)
        push!(issues, "$(length(high_missing_markers)) markers have >20% missing data")
    end
    
    # Individuals with high missing rate
    high_missing_inds = findall(m -> m > 0.2, missing_per_ind)
    if !isempty(high_missing_inds)
        push!(issues, "$(length(high_missing_inds)) individuals have >20% missing data")
    end
    
    is_valid = isempty(issues)
    
    return (valid = is_valid,
            issues = issues,
            n_individuals = n_ind,
            n_markers = n_markers,
            missing_rate = sum(genotypes .== missing_code) / length(genotypes),
            missing_per_marker = missing_per_marker,
            missing_per_individual = missing_per_ind)
end

"""
    validate_phenotypes(phenotypes::Vector{Float64})

Validate phenotype data.

# Returns
Named tuple with validation results
"""
function validate_phenotypes(phenotypes::Vector{Float64})
    n = length(phenotypes)
    n_missing = count(isnan, phenotypes)
    n_valid = n - n_missing
    
    valid_pheno = filter(!isnan, phenotypes)
    
    issues = String[]
    
    if n_valid < 10
        push!(issues, "Too few valid phenotypes ($n_valid)")
    end
    
    if n_missing / n > 0.5
        push!(issues, "More than 50% missing phenotypes")
    end
    
    # Check for outliers (> 4 SD)
    if n_valid > 2
        μ = mean(valid_pheno)
        σ = std(valid_pheno)
        n_outliers = count(y -> abs(y - μ) > 4σ, valid_pheno)
        if n_outliers > 0
            push!(issues, "$n_outliers potential outliers (>4 SD)")
        end
    end
    
    return (valid = isempty(issues),
            issues = issues,
            n_total = n,
            n_valid = n_valid,
            n_missing = n_missing,
            mean = n_valid > 0 ? mean(valid_pheno) : NaN,
            std = n_valid > 1 ? std(valid_pheno) : NaN,
            min = n_valid > 0 ? minimum(valid_pheno) : NaN,
            max = n_valid > 0 ? maximum(valid_pheno) : NaN)
end

end # module Utils
