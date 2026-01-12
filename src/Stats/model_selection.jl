"""
    aic(log_likelihood::Float64, k::Int)

Akaike Information Criterion.
AIC = 2k - 2ln(L)
Lower is better.
"""
function aic(log_likelihood::Float64, k::Int)
    return 2 * k - 2 * log_likelihood
end

"""
    bic(log_likelihood::Float64, k::Int, n::Int)

Bayesian Information Criterion.
BIC = k*ln(n) - 2ln(L)
Lower is better.
"""
function bic(log_likelihood::Float64, k::Int, n::Int)
    return k * log(n) - 2 * log_likelihood
end
