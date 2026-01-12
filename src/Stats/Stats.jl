module Stats

using Distributions
using Statistics
using ..Types

export 
    # Likelihood
    log_likelihood_binomial, log_likelihood_multinomial,
    # Hypothesis Testing
    likelihood_ratio_test, chi_square_test,
    # Model Selection
    aic, bic

include("likelihood.jl")
include("hypothesis.jl")
include("model_selection.jl")

end # module Stats
