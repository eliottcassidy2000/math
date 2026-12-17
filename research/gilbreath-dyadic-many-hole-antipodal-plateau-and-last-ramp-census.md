# Exact dyadic Pascal punctures and marked last-ramp census

Let L be a full dyadic cube width, d≤L/2 and r≤d powers of two. On the prefix of width **L−r** with coefficient budget **2d−r**, the exact unpunctured apex-one minimum is **L/d−1**, over every field. Every minimizer factors the r low-address block as the delta at its first address. The budget is sharp for this plateau height. At L=128,d=8, the pairs (width,budget) (127,15), (126,14), (124,12), (120,8) all need exactly 15 outputs.

## Reduction to one missing cell

The [one-hole antipodal proof](https://github.com/eliottcassidy2000/math/blob/debc96cdb6d2e20183a2be9b3a44854fc68ae225/research/gilbreath-one-hole-apex-all-budget-antipodal-threshold.md) works over every field with “top output nonzero” in place of “top output one.” In the induction normalize the surviving half by its nonzero apex, or normalize the difference in the case where the upper apex vanishes; when the two outputs are disjoint their difference keeps the nonzero top. The extremizer is P+y(Q−P), where P=∏(1−x_i) on selected variables and Q=(−1)^j∏x_i for j selected variables. The sign makes the highest coefficient cancel irrespective of characteristic. Thus the same one-hole staircase and strict last-budget breakpoint hold over every field.

Put L₀=L/r, d₀=d/r, n=L₀−1 and k=2d₀−1. The [low-bit certificate](https://github.com/eliottcassidy2000/math/blob/936bea0f37de3bb7326fe94fbcad367df8557a43/research/heraclitus-pascal-low-bit-dilation-certificates.md) iterates to
```
F(2^a n,2^a k) ≥ min_(0≤j≤a) 2^j F(n,2^j k).
```
For j=0 this value is L₀/d₀−1. At j≥1, until the budget saturates, 2^j k is in the tier 2^j d₀ and is not its last budget; consequently the multiplied one-hole weight is L₀/d₀. After saturation the multiplier alone is at least L₀/d₀. The tensor upper bound proves equality. This applies for d₀=1 as well, where the seed is constant.

For rigidity use the same [strict-breakpoint mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/2de70ea645645e9bb4128a1b53346cd69148b511/research/gilbreath-pascal-dilation-forces-tensor-at-strict-breakpoints.md). At any intermediate scale write the transformed polynomial as a+x_low b. If a uses at most the sharp preceding budget, its even sheet already requires the whole targeted output, so the odd sheet is zero and b=−a. If a uses more, b has fewer than the preceding budget; b cannot have a nonzero apex by the sharp preceding breakpoint. Then both sheets are marked, which costs at least 2F(2^a n,2^(a+1)k)≥L₀/d₀ from the iterated bound above. This is too large. Thus every optimum tensors and the budget remains sharp.

## Marked restricted census on the last ramp

For full width L=2N at the [last tier 2d−1](https://github.com/eliottcassidy2000/math/blob/bb5bf27a5319a2fdb69623389682ce8598d645a8/research/hardy-gilbreath-pascal-last-tier-entire-frontier.md), omit q final addresses with 1≤q≤u=N/d and d≥2. Restrict the lower polynomial to a marked coordinate product on log₂d selected bits, and allow the upper repair only to cancel some of its coefficients. The exact number of optimal marked boards in this grammar is
```
binom(log₂N − ceil(log₂q), log₂d).
```
Equality on the ramp requires the full zero-extended output to have 2u entries and fill every omitted address. The lower sheet already has u. The upper output depends only on selected bits, hence must accept only the all-ones selected pattern, since it contains the top address. Its polynomial is only the top selected monomial; cancellation of the other d−1 terms is forced. To fill the last q addresses the lowest selected bit must be at least ceil(log₂q). This also ensures the required cancellation locations lie within the retained upper prefix: their largest possible address is N−1−2^(lowest selected bit). Choose the selected bits above this cutoff. At N=64,d=8 the counts for q=1,2,3–4,5–8 are 20,10,4,1. This census is for the named grammar, not an exclusion of nonproducts or a prime-realization assertion.
