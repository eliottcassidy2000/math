# The rare-digit CRT range is sharp even under arbitrary dilution

The [rare-digit upper theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5c1472e6fd200dfeb6771ba68ecfd395f8be521b/abstract-concepts/radix-histogram-rare-digit-crt-mixing.md) gives relative mixing through exp(c r/log(r+2)), where r is the smallest nonzero digit count. The [positive-density obstruction](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md) does not by itself test r≪k. A color-sensitive coupling makes that obstruction uniform even when k/r grows arbitrarily fast.

Fix two distinct digits in base b, of difference Δ, and use only these digits. Set m=b^ℓ−1, r=floor(c ℓ log ℓ) for a small fixed c>0. For **any** k=tℓ≥4r, permute exactly r copies of the higher digit and k−r of the other. Apart from the deterministic coset modulo g=gcd(m,(b−1)Δ), the chi-square discrepancy from uniform diverges as ℓ→∞, uniformly over such k. In particular log m of order r/log r is already large enough to fail uniform relative mixing at a sufficiently large constant, regardless of the number of additional majority digits.

## Coupling that charges a repeated draw only if a rare label is involved

Use a population of k distinct labeled objects, exactly r of them rare. Couple the s revealed positions of a without-replacement sample with independent uniform draws U_i as follows. Set the without-replacement draw V_i equal to U_i if unused; if already in the V prefix, replace it by a fresh uniform unused object. Then V is uniformly ordered without replacement. For the two colors to differ at step i, a collision must occur and either U_i or its replacement must be rare. Unconditionally the first event has probability (i−1)r/k², by the exchangeability of the used subset. The second is bounded by (i−1)r/[k(k−i+1)]. For s≤k/2 the union bound is O(r s²/k²). Thus the color-word coupling error depends on the rare count even if s²/k is large.

## Resonant slow orbit

Subtract the fixed contribution of the lower digit. The frequency orbit b^j mod m has ℓ distinct effective characters on the coset for large ℓ: b^ℓ=1, and any smaller order is a proper divisor of ℓ, at most ℓ/2, while m/g≫b^ℓ. All ℓ amplitudes agree by cyclic permutation within the exponent blocks.

For the leading test character, keep only the top M=ceil(4 log_b ℓ) weights of each cycle, so s=tM. The discarded phases alter the expectation by O_b,Δ((r/ℓ)b^(−M)): use the exact marginal probability r/k of a rare label, and sum the small geometric weights. The coupling error on the kept positions is O(r M²/ℓ²), independently of t.

With independent Bernoulli(r/k) digits the absolute Fourier product is at least exp(−C_b,Δ r/ℓ), since ρ=r/k≤1/4 and −log|1−ρ+ρ e(x)|≤C ρ||x||². The squared arguments in a cycle have bounded sum, even with the fixed Δ multiplier. Take c with 2C_b,Δ c<1. Both errors are then o(exp(−C_b,Δ r/ℓ)), whereas Parseval's contribution from the ℓ effective modes is at least (ℓ/4)exp(−2C_b,Δ r/ℓ)→∞.

The claim is a lower bound for uniform relative equidistribution, not for total variation. It explains why a proof that only improves the handling of diluted histograms still cannot reach the power-sized two-mark prime pool uniformly.
