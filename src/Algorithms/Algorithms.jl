module Algorithms

export AbstractEMAlgorithm, em_step, run_em

using ..Constants
using ..Utils

"""
    AbstractEMAlgorithm

Abstract base type for all EM algorithm implementations.
"""
abstract type AbstractEMAlgorithm end

"""
    em_step(algo::AbstractEMAlgorithm, params, data)

Perform one E-step and M-step. Must be implemented by concrete types.
Returns updated parameters.
"""
function em_step(algo::AbstractEMAlgorithm, params, data)
    error("Not implemented for $(typeof(algo))")
end

"""
    run_em(algo::AbstractEMAlgorithm, init_params, data; max_iter, tol)

Run full EM algorithm until convergence.
"""
function run_em(algo::AbstractEMAlgorithm, init_params, data; 
               max_iter=Constants.MAX_ITER, tol=Constants.CONVERGENCE_TOL)
    params = init_params
    loglik_old = -Inf
    
    for i in 1:max_iter
        # Specific implementations should return (new_params, loglik)
        # But standard em_step might just return params
        # We need a log_likelihood function interface
        params, loglik_new = em_step(algo, params, data)
        
        if check_convergence(loglik_old, loglik_new, tol)
            return params, loglik_new, true # Converged
        end
        loglik_old = loglik_new
    end
    
    return params, loglik_old, false # Max iter reached
end

end # module Algorithms
