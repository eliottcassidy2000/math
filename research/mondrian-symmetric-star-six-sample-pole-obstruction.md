# Six samples rule out the minimum symmetric-star step even with many anchors

The [symmetric-star grid bound](https://github.com/eliottcassidy2000/math/blob/d5cd3ffae6eb2e8e742369e8d4bbe29a1f607fa7/research/heraclitus_mondrian_symmetric_star_quadratic_grid_budget.md) forces an input step D≥1+b(b+1)/2 to accept every count of b bits at integral hidden heights. It rules out equality for b≥4 with a **single** upper anchor. Here is a different obstruction that allows **any number** of positive-area fixed upper anchors: for b≥5, equality requires at least one anchor strictly between the highest hidden height and the next integer grid height. So on the integer grid,
```
D ≥ 2+b(b+1)/2        for b≥5.
```
This does not determine the best larger D or cover nonsymmetric seam networks.

## Positivity of an exact sample functional

At equality the hidden jumps must be b,b−1,...,1. Translate the height x_b at the all-on setting to zero, and put T_i=i(i+1)/2. The last six hidden heights are x=−T_i, i=0,...,5, and the corresponding count function has values b−i. These six count states exist for b≥5. If the sixth is the all-off state and its height is below the upper bit port, the algebraic count formula still evaluates to zero there by the all-off balance equation; its derivation need not divide by that upper-port drop.

The balance formula for j(x) in the source, after polynomial division of each numerator by its linear denominator, gives
```
j(x) = affine in x + Σ_q R_q/(U_q−x),     R_q>0.
```
Here U_q is the translated upper anchor height, strictly above zero, and R_q is a positive multiple of (U_q minus the lower input port)·(U_q minus the upper input port). The same statement holds even when several upper anchors share a height. If every anchor is at least one grid unit above x_b, all U_q≥1.

Use the polynomial P(u)=(u−1)(u−7)², and coefficient
```
lambda_i = P(−T_i) / ∏_{l≠i}(T_l−T_i).
```
Partial fractions give
```
Σ_i lambda_i/(U+T_i) = P(U) / ∏_i (U+T_i).
```
The functional with weights lambda_i kills the affine part: its first two moments vanish by comparing the expansion at infinity, because the right side is O(U^(-3)). At every U≥1 its value on the reciprocal is nonnegative. Thus it must be nonnegative on j. Yet its value on the required six samples b−i is exactly **−11/113400**. This is a contradiction for any finite positive anchor bank at U≥1, irrespective of how many distinct anchor heights or weights are supplied. In particular, adding more upper anchors on the integer grid cannot rescue equality. The test is a six-sample dual certificate, not a coordinate-field expansion.

Exact integer replay: for T=(0,1,3,6,10,15), the six values 113400·lambda_i are
```
−2058, 11520, −30000, 41405, −28611, 7744.
```
Their sum and T-weighted sum are zero, and their sum weighted by −i is −11.

The [positive secant principle](https://github.com/eliottcassidy2000/math/blob/e396771aa749ddc066c3c2d993379d460713fb22/research/mondrian-exact-two-state-secant-schur-certificate.md) constrains two named settings; this certificate uses six settings at once. Like the [Fano cubic checksum](https://github.com/eliottcassidy2000/math/blob/58484eff98cfee77073c1585636a0a31a9d987ff/research/rh-witt-fano-cubic-checksum-minimum-integer-span.md), it discards lower-order responses deliberately. Neither result compiles a SAT instance into a perfect Mondrian tiling or proves P=NP.
