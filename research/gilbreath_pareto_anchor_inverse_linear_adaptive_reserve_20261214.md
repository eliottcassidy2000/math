# Adaptive reserve gives an inverse-linear Pareto packing error, up to log squared

For k independent Pareto(1) log-factors conditioned individually below λk, normalize bin capacity to one and let T be the total. For fixed λ>0 the optimum satisfies
```
Pr[OPT ≠ ceil(T)] = O_λ((log k)^2/k).
E[OPT − ceil(T)] = O_λ((log k)^3/k).
```
This improves the [fixed-reserve bound](https://github.com/eliottcassidy2000/math/blob/6d2429bfdc5829145db0dd55cf4190107c75dab4/research/gilbreath_pareto_anchor_exact_rounding_near_inverse_linear_rate_20261214.md) and bounds the packing contribution to [Hadamard’s periodic mean law](https://github.com/eliottcassidy2000/math/blob/fcaecbe41eb6b58b8f038cfec1b68f48137d7b0d/research/gilbreath_many_anchor_pareto_mean_phase_oscillation_20261214.md). The prime-sieve limit is taken first at each fixed k. The stored-factor cap, not physical reach, is normalized here.

## 1. Choose the light threshold after measuring the large mass

Each item X has density a/((1−a)x²) on [a,1], a=1/(λk). Put δ=1/log k, L=ΣXᵢ1_{Xᵢ>δ}, and m=ceil(T). The subset-sum moment bound in the preceding proof applies to these intervals too. In particular E L=O(log log k). With probability 1−O(k⁻³), T≤C log k and L≤(log k)/(2λ), for a constant C depending on λ. This follows by exponential Markov with sufficiently large fixed parameter; the centered log moment bounds are uniform in the interval.

For each integer 0≤j≤floor((log k)/(2λ)), set
```
εⱼ=a exp(λ(j+C₀)),        Rⱼ=Σ Xᵢ1_{Xᵢ≤εⱼ},
```
with C₀=2C+6. All εⱼ are O(k⁻¹/²) and hence below δ eventually. Then E Rⱼ=(j+C₀)/(1−a) and Σ E[(Xᵢ1_{Xᵢ≤εⱼ})²]≤Cλ εⱼ. For each j the probability Rⱼ<E Rⱼ−1 is ≤exp(−cλ/εⱼ): apply exponential Markov to the lower deviation with parameter γ/εⱼ and use e^(−u)−1+u≤u²/2 for u≥0, then take fixed γ sufficiently small. Union bound shows that all these lower bounds hold except on an event smaller than k⁻³.

Now set j=floor L on the good event. Pack items >δ by next fit using at most 2L+1 bins, and pack items in (εⱼ,δ] separately by next fit using at most (T−L−Rⱼ)/(1−δ)+1. Their total number of bins is at most
```
T + L − Rⱼ + [δ/(1−δ)] T + 2  <  T ,
```
because Rⱼ≥j+C₀−1≥L+C₀−2 and δT/(1−δ)≤2C. Thus the two groups fit in m bins. Greedy insertion of the remaining light group succeeds if m−T≥mεⱼ. Unlike the fixed-reserve proof, the needed slack is proportional to exp(λL)/k for this particular sample.

## 2. Bound the dependent rounding strip

Ignoring another O(k⁻³) event, the remaining obstruction is that T mod one is immediately below an integer at distance at most C₁(log k)e^(λL)/k. We cannot multiply a marginal density by the random strip width without removing their dependence.

Partition the sample by max Xᵢ∈[b,2b) for dyadic b=1/2,1/4,…, stopping with b between k⁻¹/² and 2k⁻¹/². The omitted lower-max event has probability exp(−Ωλ(√k)). Condition in each stratum on the index of the first item ≥b. This specified item has conditional density x⁻²/(1/b−1/(2b)) on [b,2b), bounded by 2/b; its modulo-one density obeys the same bound. It is independent of the other observations under the conditioning, since all constraints then factor by index. Write L₋ for L excluding that item. Deterministically L≤L₋+1. Given the other items, replace the strip width by C₂(log k)e^(λL₋)/k, now independent of the specified item’s value. Summing over the indices, the conditional expected e^(λ L₋) is Oλ(log k) uniformly in b: each remaining observation is an upper truncation of its original distribution, and the unconditioned moment bound is
```
log E exp(λ L)
 ≤ (1/[λ(1−a)]) ∫_δ^1 (exp(λx)−1) dx/x²
 = log log k + Oλ(1).
```
Hence the failure contribution of stratum b is at most Oλ((log k)²/(kb)) times its probability. Since Pr(max<2b)≤exp(−(1/(2b)−1)/λ) for 2b≤1, the dyadic sum of 1/b times those stratum probabilities is bounded independently of k. This proves the probability bound.

Finally OPT≤2T+1 by next fit. On T≤C log k the expectation contribution of failures is Oλ((log k)³/k); on the complement use the O(k⁻³) tail and E T²=Oλ((log k)²) via Cauchy–Schwarz. This controls the error *relative to the exact volume ceiling*. It does not bound the separate Fourier approximation error in the mean rounding phase or make a growing-menu prime-sieve claim.
