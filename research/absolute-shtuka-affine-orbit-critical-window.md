# The affine orbit transition has an explicit 1/k window

In the [weighted orbit law](./absolute-shtuka-uniform-orbit-period-deficit-critical-rank.md), let the near-identity affine defect have an integral zero and linear rank b≥1. Let k be precision, P_k be the period of a uniform point, and tilt by P_k^(−γ). Write N=u p^s for the small-precision full order, W for the point's defect valuation at that return, and choose w_0 so the Haar tail is exactly Pr(W≥w)=C p^(−bw) for w≥w_0. Then for |γ−b|≤1/2 the joint tilted law of tame period and p-exponent is within
```
O(1/k + |γ−b|)
```
in total variation of the following finite register: the tame period is u, w ranges from w_0 to k−1 with weights **p^((γ−b)w)**, and the p-exponent is s+k−w. Constants may depend on the fixed local return. In particular this describes a window where γ may vary with precision, rather than taking either fixed-γ limit first.

## Uniform shell comparison

Put ε=γ−b and A_k=Σ_(w=w_0)^(k−1) p^(εw). Multiply the unnormalized law by p^(γ(s+k)). On W=w<k the p-exponent is s+k−w. With full tame factor this contributes u^(−γ) C(1−p^(−b)) p^(εw) on each shell in the geometric range. The following errors have total unnormalized mass O(1+p^(εk)), uniformly on the stated interval of γ:

- Below w_0 only finitely many shells occur, of bounded scaled weight.
- The deep shell W≥k has Haar mass C p^(−bk) and period at least 1, so costs at most O(p^(εk)).
- Missing tame factors are handled by the [exact-order decomposition](./absolute-shtuka-affine-period-smith-shared-divisor-blocks.md), not by assuming independence from W. If a block of dimension f_i vanishes modulo p^k, and its defect rank is b_i, the other blocks impose a joint probability O(p^(−(b−b_i)w)) at W≥w. The total contribution at this shell is O(p^(−f_i k+(b_i+ε)w)). For b_i≥1 sum geometrically from the largest w and use f_i≥b_i; for b_i=0 sum with the factor p^(−f_i k). These sums have the required bound.

After normalization the TV error is O((1+p^(εk))/A_k). The ordinary finite geometric-sum formula bounds this by O(1/k+|ε|), and gives the normalization as well:
```
E[P_k^(−γ)] = p^(−γ(s+k)) [u^(−γ) C(1−p^(−b)) A_k + O(1+p^(εk))].
```

## Three scaling limits

For any γ_k→b the approximation error tends to zero. Write J_k=v_p(P_k) and D_k=s+k−v−J_k, where v is the least full defect valuation.

1. If k(γ_k−b)→λ∈R, then J_k/k tends to the distribution on [0,1] with density proportional to **p^(−λx)**. This follows from the Riemann sum on w/k and x=1−w/k. At λ=0 it is uniform.
2. If γ_k<b and k(b−γ_k)→∞, then (b−γ_k)D_k tends to an exponential of rate log p, since the geometric shell weights favor the low end and the upper truncation is negligible.
3. If γ_k>b and k(γ_k−b)→∞, then (γ_k−b)J_k tends to the same exponential, with the geometric shell weights now favoring the high end.

The third item bridges to [Euler's fixed-supercritical unscaled law](./absolute-shtuka-supercritical-affine-orbit-limit.md); the two limits have different scaling. At rank one, uniformly sampling orbits is the central point γ=1. None of these statements concerns arithmetic gluing across primes.

## Archive connections

- [Totient-tail crossover](./erdos50-fixed-tail-integer-height-crossover.md) exposes the transition missed by taking either fixed-parameter limit first. Here the parameter is the inverse-period exponent, not the cutoff of the independent prime model.
- [Rare-residue excursion law](./gilbreath_rare_residue_escape_tail_and_moments.md) separates typical and reweighted escape times. The relative shell count here supplies the analogous reweighting exactly.
- [Tournament metagraph atlas](../00-navigation/METAGRAPH-ATLAS.md) keeps separate named count layers before aggregating. Here the tame block's possible vanishing and the p-valuation must stay coupled through the estimate; separate marginal bounds would lose the uniform error.
