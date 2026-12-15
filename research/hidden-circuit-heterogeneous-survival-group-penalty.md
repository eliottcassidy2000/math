# Unequal erasure rates need a group-size penalty in the Gaussian window

The [common-survival marked-erasure theorem](https://github.com/eliottcassidy2000/math/blob/4ca62f7eec4b2e3bf24937fc1a2403e9427f4511/research/ramanujan_hidden_xor_critical_gaussian_window_marked_erasures.md) gives the full window when all candidate supports survive at the same rate. One decoder can recover the optimal window **simultaneously at several different rates**, without seeing the true rate. The correction is to subtract the log of the number of candidates in each rate class.

Use its fresh-packet experiment: hidden Walsh circuit T, full-word density 1+ρ χ_T against the fair law; erase with a flagged pattern independent of the word, iid across packets. Partition the distinct nonzero candidate masks into G known strata. In stratum g there are M_g masks and every one survives a packet with probability s_g. Survival flags may be arbitrarily correlated across candidates in a packet. Set
```
κ = atanh ρ,   j = (1/2)log(1−ρ²),   I=j+κρ,
μ_g=ms_g I,   σ_g²=ms_g[(1−ρ²)κ²+(1−s_g)I²].
```
The raw log likelihood L_U of candidate U is the sum of j+κχ_U over its surviving packets. Assume G is fixed, each M_g and ms_g and σ_g diverge, 0<ρ≤ρ₀<1, and (μ_g−log M_g)/σ_g→x_g finite. Then
```
choose U maximizing  L_U − log M_(group(U)).
```
For every true circuit in g its success probability tends to Φ(x_g), uniformly in which mask in g is true. The asymptotic minimax success is min_g Φ(x_g). With any fixed group prior weights and the uniform prior within each group, the asymptotic Bayes success is sum_g w_g Φ(x_g). A finite positive group prior weight would change the penalty by only O(1).

**Upper bound on competition.** For every wrong U, E_T exp(L_U)=1. Conditional on the full mask history, on each packet where U survives, its observed parity is fair under T: marginalizing the true perturbation never adds a Walsh moment at a distinct mask. Therefore, for any z>0,
```
Pr_T(some wrong U has L_U−log M_(group(U)) ≥ z) ≤ G exp(−z).
```
Compare the true penalized score with εσ_g, apply the true-score CLT from the common-survival argument, and then send ε down to zero. This gives the uniform success lower bound Φ(x_g) without declaring the scores in different strata independent. As a minor extension, the same competition bound works for growing G whenever log G=o(min σ_g). With a nonuniform allocation π_g replace the penalty by log(M_g/π_g); the wrong-score tail bound is then exp(−z), exactly, but class g pays the extra log(1/π_g).

**Optimality.** Even a decoder told the true group cannot improve within-group uniform-prior success: apply the common-survival theorem with its M_g masks. It gives upper bounds for the group-uniform Bayes averages, hence also for worst-mask minimax success. The penalized scan attains them simultaneously.

**Why raw likelihood is not enough.** Take two disjoint coordinate banks, each with enough dimensions for the chosen number of masks. In each packet retain the entire fast bank, and retain the slow bank together with probability 1/2, flagged. Take any fixed bias ρ∈(0,1), and M_fast≈e^(mI), M_slow≈e^(mI/2), so both groups are at their own 1/2-success center. Under a slow alternative the fast bank is independent and fair. Its largest wrong log likelihood is mI+o_P(√m), by the same common-survival lower proof (there is no exceptional matching to remove under a fair bank). The true slow log likelihood is mI/2+O_P(√m). Thus the raw maximum-likelihood decoder fails on the whole slow group with probability tending to one, even though the penalized scan succeeds there with probability tending to 1/2. Opposite conclusions result from different priors/read classes, not from more erasure information.

This compares a known rate-class bank with another marked observation design. It does not infer a common frame from unlabelled channels or transfer the packet law to actual prime windows.
