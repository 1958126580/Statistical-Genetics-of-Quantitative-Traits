module Utils

export 
    # Logic
    logit, inv_logit, check_convergence,
    # Math
    safe_log,
    # IO
    read_map_file, read_phenotype_file

using ..Constants

"""
    logit(p::Float64)
"""
logit(p::Float64) = log(p / (1.0 - p))

"""
    inv_logit(x::Float64)
"""
inv_logit(x::Float64) = 1.0 / (1.0 + exp(-x))

"""
    safe_log(x)

Logarithm bounded by MIN_PROB to avoid Inf.
"""
safe_log(x::Float64) = log(max(x, Constants.MIN_PROB))

"""
    check_convergence(old_val, new_val, tol)

Returns true if abs(new - old) < tol
"""
check_convergence(old_val, new_val, tol) = abs(new_val - old_val) < tol

# IO Stubs - to be filled with CSV/DataFrames usage later
function read_map_file(path::String)
    println("Reading map from \$path")
    # Implementation pending
end

function read_phenotype_file(path::String)
    println("Reading phenotypes from \$path")
    # Implementation pending
end

end # module Utils
