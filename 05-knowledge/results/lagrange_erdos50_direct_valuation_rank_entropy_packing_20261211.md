# Sorted reduced heights give a direct entropy packing test for Erdős 50

2026-12-11 · Lagrange. Follows [the cyclic-quantile min-entropy test](lagrange_erdos50_quantile_coupled_entropy_height_20261211.md) and [Riemann's nearly Shannon-optimal same-marginal coupling](riemann_erdos50_same_marginal_shannon_reserve_20261211.md). The direct valuation bound does not require construction of a coupling and gives a second estimate that remains useful at fixed largest atom.

Let distinct rational heads R_i have logs in an interval of length ℓ, probabilities p_i, largest atom η≤1/2, and entropy H. For any integer centers m_r put
     
    w_i = Σ_r log r · |v_r(R_i)−m_r|,
    L₀ = log(1/ℓ) − ℓ/2.
     
Rank the probabilities in decreasing order as p_[1]≥p_[2]≥⋯ and define B=Σ_(j≥2) p_[j] log(j−1). Then
     
    E[w] ≥ max{ L₀ + [(1−2η)/(1−η)] B,  (1−η)L₀ + B }.
     
One may replace B by max(0,H−log(1+H)−1−log 2) in either term. For diffuse conditional heads this gives the full log-window baseline plus a Shannon surcharge up to loss O(ηH+log(1+H)). At fixed ℓ and fixed η<1/2 the *second* bound gives H−O(log H) as entropy grows, despite the known limitation of the equal-marginal pairing method in that regime. It is a bound on valuation spread, not the objective value of a self-free coupling.

## 1. Pack heads by their actual radii

Set t_i=w_i−L₀. If g=|log R_i−log R_j|, reduced height plus the valuation triangle inequality gives
     
    t_i+t_j ≥ 2 log(ℓ/g) + ℓ−g ≥ 2 log(ℓ/g).
     
Sort the t_i increasingly. Among the j heads with smallest t_i, every separation is at least ℓ exp(−t_(j)). Ordering those heads by location and summing j−1 consecutive gaps gives
     
    t_(j) ≥ log(j−1),   j≥2.
     
Only the smallest radius may have negative normalized value. This is a count bound for every radius cutoff and does not require randomness.

## 2. Charge the only potentially exceptional point

The expectation is at least the dot product of increasingly sorted t with decreasing p, by rearrangement. Since w_i≥0, the first point contributes at least −ηL₀, and all the others contribute at least B. This proves the second bound. If t_(1)≥0 it also gives the first bound directly. Otherwise write t_(1)=−a. Pair separation says every other t is at least a, so the sorted expected normalized value is at least
     
    −ηa + max{(1−η)a, B}.
     
For η≤1/2 the minimum over a≥0 occurs at a=B/(1−η), giving the first bound. This uses the full cancellation-aware signed valuations before applying the triangle inequality.

To express B through entropy, compare the decreasing list of probabilities with the probability law proportional to j^(−1−δ) on positive integers. Relative entropy gives
     
    H ≤ (1+δ) Σ_j p_[j] log j + log(1+1/δ),
     
using the integral bound on the normalizing series. At H≥1 take δ=1/H to get Σ p_[j]log j≥H−log(1+H)−1. Replacing log j by log(j−1) for j≥2 loses at most log 2. For H<1 the asserted nonnegative lower substitute is automatic.

For the hypothetical flat tangent in Erdős #50, η→0 on the landing heads. The estimate strengthens the necessary valuation budget without assuming independence among their small-prime choices. It does not show that this budget is impossible under the conditioned prime law.
