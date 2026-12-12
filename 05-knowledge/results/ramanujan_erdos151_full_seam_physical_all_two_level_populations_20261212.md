# No ratio threshold for the physical two-level full seam

December 12, 2026. The six balanced schedules give the **exact physical optimum on every two-level population vector**, at any positive integer scale and imbalance. The ratio 2+√3 is a threshold for the one-representative sampler, not for the physical optimum on these rays. More generally, for arbitrary positive populations, the minimum excess is at least twice the square of the smallest population, with an exact criterion for equality.

Use Gauss's order (a,b,c,d,e,f) = (ABC, ACB, BAC, BCA, CAB, CBA). Write m=a+b+c+d+e+f, D=a+d+e, and k=min(a,b,c,d,e,f). The baseline is m²+D. For two-level populations, the exact red minimum is
```text
m²+D + min(bc+a min(b,c), cf+d min(c,f), bf+e min(b,f)).
```
The formula also holds with arbitrary positive populations if at least one of the triples (a,b,c), (d,c,f), (e,b,f) equals (k,k,k); there are then no ratio limits on the other three populations.

## Physical excess and induction on the minimum population

For a pair of layers i,j, set e_ij to their six cross-contact red count minus 2. The physical excess E above m²+D is the sum of e_ij. The [two-layer test and three-layer inequality](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md) give e_ij≥−1 and nonnegative excess in every three-layer restriction. A negative contact is possible only between distinct doubled words. If e_uv=−1, every other layer contributes at least 1 to e_uw+e_vw. Removing u,v therefore accounts for at least m−3 excess. If at least three layers remain, their excess is nonnegative by averaging the three-layer inequality.

We prove E≥2k² for every valid palette with all six populations at least k.

* If all pairs are nonnegative, choose one representative uniformly and independently from each type. Every resulting six-layer restriction has excess at least 2. Its expected excess is the sum of the excess between distinct types, divided termwise by the products of their populations. Each denominator is at least k² and every numerator is nonnegative. Hence E≥2k², including the nonnegative same-type contacts.
* If a negative pair exists and k=1, the removal charge alone is at least m−3≥3, so equality is impossible. If k≥2, after deleting it every type still has at least k−1 layers. By induction,
  `E ≥ m−3+2(k−1)² = 2k² + m−4k−1 > 2k²`,
  since m≥6k. The same displayed bound also applies for k=1 with the remainder estimate above.

In the nonnegative case equality requires every one-per-type restriction to be an excess-2 minimizer, and any positive contact to have both endpoint types at population k. The [six-signature census](https://github.com/eliottcassidy2000/math/blob/7132a375125547b3b78afd2b0c4312f95a9d7646/05-knowledge/results/riemann_erdos151_full_seam_sharp_sampling_ratio_2_plus_sqrt3_20261212.md) shows each minimizing signature has exactly two positive contacts: one of bc, cf, bf and one mixed contact supplying the adjacent a, d, e respectively. Thus at least one specified triple must consist entirely of population k. Conversely its tied clone schedule attains precisely 2k² by [Gauss's six explicit signatures](https://github.com/eliottcassidy2000/math/blob/07ae1099a4eee85d02361b9cf0b05bcd3fda8d41/05-knowledge/results/gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md). This proves both directions of the equality criterion. In particular every physical equality case has no negative layer pair.

## Covering all two-level rays

By [Shannon's exact corner envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), the sampler can underprice the clone schedules only when the heavy types are exactly one or two doubled words, with all singleton words light. On both patterns, at least one doubled word is light. It and the corresponding two light singleton words form one of the three minimal triples. The induction gives the exact physical cost there for every heavy population, even when the sampler has a quadratic deficit. On all remaining rays the sampler and the physical clone already agree. In particular this covers the complete set of 64 possible heavy masks, not just the balanced population box.

A concrete separation: take a=d=20 and b=c=e=f=2. The physical minimum is 2,354; the weighted sample lower bound is only 2,110. The gap 244 is exactly 4(10²−4·10+1). The obstruction is not a per-pair defect: every negative contact extracted from a physical seam spends m−3 across the rest of the seam, whereas the weighted sampler tries to reuse the same saving on many copies.

This does not claim the six schedules suffice for all populations with three or more distinct levels, or decide the unrestricted Erdős #151 conjecture.
