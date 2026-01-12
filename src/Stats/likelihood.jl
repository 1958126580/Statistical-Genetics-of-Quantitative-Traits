"""
    log_likelihood_binomial(n::Int, k::Int, p::Float64)

Log-likelihood for Binomial distribution.
"""
function log_likelihood_binomial(n::Int, k::Int, p::Float64)
    # log(C(n,k) * p^k * (1-p)^(n-k))
    # We can ignore Combinatorial constant for maximization purposes usually,
    # but for true LL value:
    return logpdf(Binomial(n, p), k)
end

"""
    log_likelihood_multinomial(counts::Vector{Int}, probs::Vector{Float64})

Log-likelihood for Multinomial distribution.
"""
function log_likelihood_multinomial(counts::Vector{Int}, probs::Vector{Float64})
    return logpdf(Multinomial(sum(counts), probs), counts)
end

"""
    score_statistic(n::Int, k::Int, p0::Float64)

Score statistic for Binomial parameter p at H0: p=p0.
U(p0) = (k - n*p0) / (p0 * (1-p0)) (derivative of LL)
"""
function score_statistic(n::Int, k::Int, p0::Float64)
    return (k - n * p0) / (p0 * (1.0 - p0))
end
