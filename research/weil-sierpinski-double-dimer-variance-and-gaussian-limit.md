# Double-dimer loops on the gasket have an exact variance and a Gaussian limit

Use the uniform vertex-glued Sierpiński gasket and the two boundary types in [Euclid's exact double-dimer recurrence](https://github.com/eliottcassidy2000/math/blob/b648be0fae6336dbf561fe4fe16f2eb176941b2f/research/euclid-sierpinski-double-dimer-loop-count.md). The observable is the number L_k of alternating loops after common edges have been removed; any open path between corner differences is excluded. Agreeing root masks have β=3, differing masks β=−1. The exact variance is

```
Var L_k = 5(3^k−1)/64 − 3k²/32 + β k(4k²−15k+17)/96.
```

In particular for either fixed boundary type, ((L_k-E L_k)/3^{k/2}) converges in law to the centered normal of variance **5/64**. The boundary changes the polynomial lower-order term, not the leading fluctuations. Neither the random gasket matching nor its limit is the cubic-lattice dimer measure.

## Reveal one seam at a time

Let h be the number of remaining levels at a node. Euclid’s means give (E_A L_{h-1}-E_B L_{h-1}=(h-1)/2). At an A-node (masks agree), its fair seam bit either gives three A-children and no loop, or three B-children and one loop. These two conditional expectations differ by (1-3(h-1)/2). At a B-node the choices give A+B+B or B+B+B and no loop, so the difference has magnitude ((h-1)/2). The centered *innovation* is the chosen value minus the average of the two choices. Its conditional variance is respectively ((5-3h)^2/16) or ((h-1)^2/16).

These are martingale differences for top-down revelation (no independence between type and seam count is assumed). At depth j the expected number of A-nodes is ((3^j+β)/4), since each generation adds (3^j/2) to this expectation. Orthogonality therefore gives
```
Var L_k = (1/16) sum_{h=1}^k [
  3^(k−h)(3h²−9h+7) + β(2h²−7h+6)
].
```
The geometric sum in the first term is (5(3^k−1)/4−3k²/2). The ordinary sum in the second is (k(4k²−15k+17)/6). At k=2, for example, the A histogram (1,11,3,1)/16 has variance 7/16, agreeing with the formula.

## Why the Gaussian limit follows despite hidden boundary types

Cut the recursion tree at depth k−b for a *fixed* bottom height b, and reveal the entire history above it. Conditional on this history, the centered bottom subtrees are independent, each with one of the two height-b laws. Let X_j be the number of A-nodes at depth j. Given the previous generation, the next type count has expectation (X_j+3^j/2), and conditional variance bounded by ((9/4)3^j): node contributions are independent and take two values at distance at most three. Thus (X_j-E X_j) is a martingale with variance (O(3^j)); (X_j/3^j→1/4) in probability. The conditional variance of the centered bottom sum divided by (3^{k/2}) tends, for fixed b, to
```
(Var_A L_b + 3 Var_B L_b)/(4·3^b).
```
Individual centered summands are bounded by a constant depending only on b, so the normalized array obeys the elementary bounded-array central limit argument (Taylor expand the conditional characteristic functions). The unrevealed-to-revealed conditional mean fluctuation is the sum of the *upper* seam innovations. Its second moment after normalization is bounded by (C\sum_{h>b}h^2 3^{-h}) uniformly in k, by the conditional variance bounds and the (3^{k-h}) nodes at residual height h. This tends to zero as b→∞. The bottom Gaussian variance tends to 5/64, proving the limit.

The [affine seam chart](https://github.com/eliottcassidy2000/math/blob/96436b3a053e40be26027a3f05b7f8f97b569806/research/heraclitus-dec21-paper-digest-sierpinski-seams-and-dimers.md) supplies fair independent seam choices, while the type-dependent innovations keep the nonlocal loop reward. This is why the sum is not binomial even though edge events can be tested by affine constraints. In the [AIRR Berry–Esseen paper](https://airr.science/papers/ARR-2026-76EK2VHWCA8B3RWX/versions/v1/) inputs are independent; the independent array above appears only *after conditioning*, so its numeric bound must not be applied unconditionally to the full loop count. The [weighted-gasket isotropization](https://github.com/eliottcassidy2000/math/blob/7b5370be5d524171fa88cdcfa1bd220762e4b29a/research/weil-paper-digest-sierpinski-seams-moore-and-observers.md) changes the seam coin probabilities and is outside this calculation.
