# Rooted BSD triangle readout has a sharp harmonic gap

[Euler's modular round-robin labels](https://github.com/eliottcassidy2000/math/blob/9e86fd47e19005425611fb2f8658a3ebedf43725/research/euler-bsd-quaternion-tournament-prime-grid-margin.md) separate **all** triangle signs by a volume gap of order n⁻⁵. If the target is exact switching-class recovery without sign errors, one named root is already enough. In this setting a weighted panel has a much larger gap, and its order is sharp in a natural planar-root model.

Let there be m=n−1 leaves. Use a Hermitian matrix with diagonal one and each oriented imaginary edge label multiplied by its tournament sign as in Euler's construction. In the model, labels on root–leaf edges lie in the ij-plane and labels on leaf–leaf edges are along the common normal k. Labels and magnitudes are fixed before seeing the signs. Require positive definiteness for every tournament.

**Theorem.** For fixed positive volume parameter r, the largest possible uniform minimum gap between the two values of a rooted triple volume, in this model, has order
```
r / [m² log(2m)].
```
The lower bound uses rational labels. The theorem concerns the finite determinant readout, not the manuscript's arithmetic Gram realization. In particular it does not claim this is the best gap for simultaneously measuring triangles that miss the root.

## Rational lower bound: spend more weight on close angles

Number the leaves i=0,…,m−1 and write H_m=Σ_(j=1)^m 1/j. Give the edge from the root to i the label
```
a (i_unit + (i/m) j_unit),   a = 1/[8 ceil(√m)].
```
Give leaf edge i,j the label b_ij k_unit, where b_ij=1/[16 H_m |i−j|]. The root star's off-diagonal block has norm at most a√(2m)≤√2/8. The leaf block's largest absolute row sum is at most 1/8. Their sum is <1, so every sign matrix gives positive definiteness. This uses the true star norm rather than charging its largest row sum.

For any rooted triangle the absolute triple product is *exactly*
```
a² · b_ij · |i−j|/m = a²/(16 H_m m).
```
The distance-dependent weights cancel the angular spacing. The two signed volume values differ by four times r times this triple product, hence by ≫r/(m² log(2m)). Every rooted sign is read, and the root-gauge reconstruction recovers the switching class. If signs can be arbitrary bad, one root still gives no redundancy; the [multiple-root distance theorem](https://github.com/eliottcassidy2000/math/blob/ee03f9c1e55fbe5f1b1b0cec2d353d5fb1aee74d/research/bsd-quaternion-tournament-noisy-triangle-bank.md) is a different bank.

## Matching upper bound in the planar-root model

Write the root-label lengths as a_i and their angles modulo π as θ_i; let b_ij≥0 be the absolute leaf-label lengths. If two labels are collinear or zero then the minimum gap is zero, so assume otherwise.

1. Average the PSD matrices over leaf-edge orientations while fixing the root signs. The leaf off-diagonal block vanishes. The resulting star is PSD, so Σ_i a_i²≤1.
2. For any leaf cut A|B, use quaternion test coordinates 1 on A, k_unit on B, and zero at the root. Choose the crossing signs to make every crossing term negative. Within each shore all terms have zero real part. The quadratic form gives 2Σ_cross b_ij≤m. Averaging the cut with independent fair sides gives Σ_(i<j) b_ij≤m.
3. Let δ=min_(i<j) a_i a_j |sin(θ_i−θ_j)| b_ij. At least m/2 root labels have a_i²≤2/m; let there be s such labels, ordered on the projective circle of length π. For a fixed step l around their cyclic order, with 1≤l<s/2, the sum of the forward arc lengths is lπ. The sum of their reciprocals is therefore at least s²/(lπ), by Cauchy–Schwarz. Since absolute sine is at most forward arc length, summing the distinct unordered pairs over these steps gives
```
Σ_good 1 / [a_i a_j |sin(θ_i−θ_j)|] ≫ m³ log(2m).
```
The small cases can be absorbed into the constant. Every pair demands b_ij at least δ times the corresponding reciprocal. The total leaf weight bound gives δ≪1/[m² log(2m)]. The volume gap is 4rδ.

The exact cancellation borrows the [marked root-star viewpoint](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb); the alternating cut tests the full Gram constraint rather than just pair minors, as in the [BSD comparison map](https://github.com/eliottcassidy2000/math/blob/0ceda15314a79ab173dac439ac799eebc1614d89/research/bsd-rank-method-common-quotients-marked-jets-transfer.md). The harmonic loss is forced by *all angular scales*, not just the closest pair. This is why borrowing leaf weight from well-separated pairs improves the naive uniform panel yet does not remove the logarithm in this model.
