# A biased root can make two tree reads adaptive

This is an exact boundary of the [fair-prior two-read result](https://github.com/eliottcassidy2000/math/blob/b0799d65574a2ed326eed543a88b080510b6ead7/research/erdos-tree-broadcast-adaptivity-first-appears-at-three.md), separate from the [symmetric finite gains and asymptotic sampling bound](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md).

**Proved:** in a regular tree with a homogeneous binary channel of nonnegative correlation, the stationary root prior, like the fair prior, never gains from feedback at two same-depth leaf reads. For the channel p=P(1|0)=1/5, q=P(0|1)=2/5 at depth two and any branching degree at least two, feedback strictly helps **exactly** when the root-one prior β lies in (9/20, 11/24). The maximum gain is 14/8125, attained at β=59/130. The first observed zero calls for a different branch, and a one calls for the same branch.

## Exact criterion

For each possible seam (the least common ancestor of the leaves), write the signed joint weights as β P(ab|root=1)−(1−β)P(ab|root=0). Conditional exchangeability writes these weights as (s₀−m,m,m,s₁−m), where m is the mixed weight and s_b is the fixed signed first-bit marginal. Equal depth and regularity make all second-read seam types available after either first bit. The branch-wise sum of absolute weights is
```
|s_b−m|+|m| = |s_b|+2 dist(m,[min(0,s_b),max(0,s_b)]).
```
The probability of a correct optimal root guess is half of one plus the sum of absolute weights. Thus each branch separately maximizes distance to its own interval, while a fixed bank must use the same m in both. This gives a direct, necessary and sufficient feedback test: feedback helps iff the two maximizer sets have empty intersection. Only the minimum and maximum attainable m need testing, by convexity (if a shared interior point maximizes both, a shared endpoint also exists). In particular, when the m have one weak sign, the farthest-from-zero m works on both branches. This part needs only exchangeability and equal first marginals across the bank, not a tree.

## Stationary prior, nonnegative correlation

Write λ=1−p−q, π=p/(p+q), h=leaf depth, j=seam depth and k=h−j. For a stationary root the unconditioned mixed probability is π(1−π)(1−λ^(2k)), since the two descendant bits are independent given their common ancestor and have covariance π(1−π)λ^(2k). The difference in mixed probabilities under the two root hypotheses is λ^h(1−2π)(1−λ^k), by conditioning on the bit at the seam. Combining these at β=π gives
```
m = π(1−π)(2π−1)(1−λ^k)(1+λ^k−2λ^h).
```
For 0≤λ≤1, the last two factors are nonnegative since 1+λ^k≥2λ^h. Therefore the sign cannot depend on the seam. If p+q=0 the outcome is deterministic, and if π is 0 or 1 the prior already guesses the root.

The same sign certificate holds when branching and channel change by level, provided the two-state channels all preserve the same π and each correlation is nonnegative. If α is the product to the seam and γ the product from the seam to the leaves, replace λ^k by γ and λ^h by αγ in the displayed formula. Its sign follows from 1+γ≥2αγ. Thus even strongly nonuniform levels do not create a two-read feedback gain under a shared stationary prior. This is a finite-budget complement to the [nonuniform symmetric sampling result](https://github.com/eliottcassidy2000/math/commit/10b38e0db79a38acc6d4facfd0d3562ba644200c), not an estimate about its large budgets.

## Sharp hostile example

For (p,q)=(1/5,2/5) at depth two the following entries are conditional probabilities multiplied by 625. The middle column is for *each* of 01 and 10.
```
seam              root       00    mixed    11
same branch        0         340    110      65
same branch        1         220    130     145
different branch   0         324    126      49
different branch   1         196    154     121
```
They follow from the conditional Bernoulli mean 1/5 or 3/5 after the branch bit, then mixing over that bit; different branches instead factor given the root. The mixed signed weights times 625 are 240β−110 and 280β−126, respectively. They have a common weak sign outside the claimed open interval. Inside it, both 00 signed weights are negative and both 11 signed weights are positive. Therefore on first bit 0 the different branch strictly improves over the same branch by (280β−126)/625 in total success; on first bit 1 the same branch improves over the different branch by (110−240β)/625. The adaptive advantage over the *best* fixed bank is their minimum, peaking where the two lines meet. All of these comparisons use exact conditional masses, not Monte Carlo.

## Transfer test, not a prime result

The [adaptive pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) tracks what a nonlinear read can lose when one substitutes a global redundancy count. The exact sidecar here is the *signed mixed mass*, and the explicit failure is a sign crossing. The [Gilbreath adversarial read bank](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md) has different quantifiers: its address-dependent probes and rival sets are not automatically exchangeable. A distribution on candidate tapes would need to pass that check before importing the sign criterion. Nothing here bounds actual prime adjacency or Gilbreath's leading entry.
