# A smaller moving gap to half radius: m^(24/25)

The [exact-count sparse/dense proof](https://github.com/eliottcassidy2000/math/commit/0db7175ff62cf9f18d118a9f5f40e2e8f29c893b) yields a larger range after two quantitative refinements. In the same twisted completion model, the full relative divisor-corrected Gumbel law holds at every clock length, for fixed-size and Poissonized banks, uniformly for
```
r ≤ m/2 − m^(24/25).
```
This improves the sufficient power gap, not the central-window obstruction or a sharp threshold. It uses [the exact periodic core lemma](https://github.com/eliottcassidy2000/math/commit/d5aee6d9c9c5b663446531e1a075af6388cf35e8) and retains the miss-weighted short/bulk deletion in the cited proof.

## Two sharper budgets

1. **Short words are separated by m/max(d,e), not merely m/lcm(d,e).** This is the [rectangular block count](https://github.com/eliottcassidy2000/math/commit/1162636a53a25ae81ffd3eaf64e6e829ca966b82). Gauge both periods by the common dyadic sign, so the two words become ordinary periodic words of periods d,e. On each gcd residue class, compare row-constant and column-constant arrays in the least-common-multiple rectangle. Any nonzero discrepancy costs at least the shorter side of the rectangle: for i marked rows and j marked columns the count is i(b−j)+(a−i)j, whose nonzero minimum is at least min(a,b). Repeat over the physical length. Thus short periods up to R have overlap ratio exp(−Ω(η²m/R)) for η=1/2−r/m, making a larger R possible while trimming short centers.
2. **Half-defect repair has a better binomial prefactor.** With β=θ−cη bounded away from zero, put λ'=2sqrt(β(1−β)), where θ=r/m. For h Bernoulli trials at density β,
```
Pr(Bin(h,β)≥h/2) ≥ c_1 (λ')^h / (1+η sqrt(h)).
```
Indeed the first term at ceiling h/2 is at least c_2 (λ')^h/sqrt(h+1). Sum the next Ω(min(sqrt(h+1),1/η)) terms: each is within a fixed factor of that first term, because the binomial ratios over k steps pay exp(−O(k²/(h+1))) and the Bernoulli odds pay exp(−O(ηk)). For bounded h the first term alone covers the constant. Thus for h=O(η^(−2)log m) the penalty is only polylogarithmic, not a power of η.

## Explicit exponents in the same proof

Assume η≥m^(−1/25) and take the short cutoff R=m^(9/20). As before intersecting ball ratios are at most 1−2η for all distinct centers, and at most O(η^(−1)λ^j) at separation j, with λ=2sqrt(θ(1−θ)). Below a fixed positive θ use the small linear radius theorem. Use the sparse/dense cutoff L_d=ceil((19/16)log d/|log λ|) for d>R. Far shifts contribute
```
O(η^(−1)d^(−3/16)) = o(η)
```
since (9/20)(3/16)>2/25. Thus the unchanged sparse census, including identity, pays for all K≤dη³/(B log²m): its entropy is d/(K+1) in base 2 while its Cauchy–Schwarz miss exponent has an additional Ω(η d/(K+1)). In the dense case the exact core threshold still holds because (9/20)>11/25. The core half-period e is O(η^(−3)log²m) and the physical defect size h is at most L_d/2. Choose the Bernoulli coupling deficit c small enough that (19/32)|log λ'|/|log λ|≤0.596. Thus (λ')^h≥Ω(m^(−0.596)). The physical stabilizer contributes at least (m/e)/h² disjoint defect translates. By refinement 2 the expected number of half-defect successes is at least
```
m^0.404 η^7 / polylog(m) ≥ m^0.124 / polylog(m).
```
This exceeds the log census O(η^(−3)log²m) for all ancestor centers and plausible defect masks, which is at most m^0.12 polylog(m). The Bernoulli coupling error exp(−Ω(η²m)) is smaller still. Thus one short hit repairs all assigned dense descendants with stretched-exponentially small error.

The short-bank pair overlap bound is exp(O(R)−Ω(η²m/R)); it beats the short count because 1−2/25−9/20>9/20. For short/bulk decoupling, remove the exp(o(m)) good full classes at distance ≤m^(3/5) from a short center, and otherwise delete the overlap with the short union. The remaining overlap intensity per class is exp(O(R)−Ω(η²m^(3/5))), stretched-exponentially small. As before, a deletion matters only if the class would have missed outside the overlap, gaining its O(1/N_m) probability before summing. All other scales are as in the cited proof: the wider logarithmic separation cutoff gives negligible ordinary volume error, bulk proximity costs exp(O(η^(−2)log²m)) neighbors while the strict pair-gap pays exp(−Ω(η m)), and the exponentially concentrated bank count (mη² as its entropy scale) permits fixed-size bracketing. These inequalities establish the displayed sufficient range with the unchanged relative divisor factor.
