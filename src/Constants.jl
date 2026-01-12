module Constants

export MIN_PROB, MAX_ITER, CONVERGENCE_TOL

"""
Minimum probability value to avoid log(0) errors.
"""
const MIN_PROB = 1e-16

"""
Maximum number of iterations for iterative algorithms (EM, Newton-Raphson).
"""
const MAX_ITER = 1000

"""
Default convergence tolerance for optimization algorithms.
"""
const CONVERGENCE_TOL = 1e-6

end # module Constants
