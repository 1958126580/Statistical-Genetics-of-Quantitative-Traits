"""
    likelihood_ratio_test(ll_null::Float64, ll_alt::Float64, df::Int)

Perform Likelihood Ratio Test.
Statistic = 2 * (ll_alt - ll_null)
Returns (statistic, p_value)
"""
function likelihood_ratio_test(ll_null::Float64, ll_alt::Float64, df::Int)
    statistic = 2.0 * (ll_alt - ll_null)
    # Ensure positive
    statistic = max(0.0, statistic)
    p_value = ccdf(Chisq(df), statistic)
    return (statistic, p_value)
end

"""
    chi_square_test(observed::Vector{T}, expected::Vector{Float64})

Pearson Chi-square test.
sum((O-E)^2/E)
"""
function chi_square_test(observed::Vector{T}, expected::Vector{Float64}) where T <: Number
    chisq = sum((observed .- expected).^2 ./ expected)
    df = length(observed) - 1 # Basic assumption
    p_value = ccdf(Chisq(df), chisq)
    return (chisq, p_value)
end
