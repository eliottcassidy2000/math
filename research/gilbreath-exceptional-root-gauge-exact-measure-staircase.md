# Exact gauge measure and its dyadic staircase at the exceptional crossing

In the [exceptional denominator-ray family](https://github.com/eliottcassidy2000/math/blob/a0249c43dd1d0339e828bef311a3baa7afed5200/research/gilbreath-exceptional-cross-sign-collision-exact-log-gauge.md), let a₀ be the first crossing, and let Φ send each sufficiently zero-padded tail to its unique nearby root. Give each absolute depth-k cylinder mass 2^(−k), i.e. on a fixed initial zero collar beginning at depth K take fair independent bits thereafter and total mass 2^(−K). Call this measure ν. For h(t)=1/log(1/t), the exact pullback of Hausdorff gauge measure on this local root Cantor set is
```
d(Φ* H^h)(x) = dν(x) / |log Φ(x)|.
```
Here Φ* denotes pullback by the injective root chart. In particular the one-sided first-crossing mass has exact oscillation:
```
liminf_(η→0) log(1/η) H^h(E∩[a₀,a₀+η]) = 1/2,
limsup_(η→0) log(1/η) H^h(E∩[a₀,a₀+η]) = 1.
```
There is no single density limit. This sharpens [Euler's two-sided local mass and first-bit asymptotic](https://github.com/eliottcassidy2000/math/blob/56f0841e2437fbd6d2f2767d01080280d367dc99/research/gilbreath-exceptional-root-gauge-first-crossing-local-mass.md).

## Exact measure comparison

Choose the collar long enough for a uniformly negative derivative, uniform upper absolute derivative, and injectivity of Φ by the first-difference estimate from the earlier proof. Consider one smaller cylinder of roots in [a₋,a₊], where 0<a₋≤a₊<1, and write λ₊=−log a₋, λ₋=−log a₊. Two subcylinder roots sharing all sites before r differ by at most C a₊^(2^r). Indeed evaluate the omitted product factors at one of the roots and use the uniform lower absolute derivative. Cover by small cylinders: a cylinder of depth r then costs at most (λ₋−o(1))^(−1)2^(−r). Covering an arbitrary Borel address subset by cylinders of arbitrarily small size with sums of their ν-masses approaching its ν outer measure shows H^h on its image is at most ν/λ₋.

For the reverse inequality, first intersect with addresses whose incoming rank j obeys j≤3r/4 at every site r beyond a fixed cutoff. The union of these sets has full ν-measure by the fair-bit strong law. For two addresses from this restricted set with first disagreement r, evaluate at one of their roots. The first changed factor gives a ratio difference at least c u^(2^j) a₋^(2^r); higher factors contribute only a relative O(a₊^(2^r)). The upper derivative bound then gives root separation at least exp(−(λ₊+o(1))2^r), because 2^j=o(2^r) uniformly on the restricted set. For any small covering set of roots, take the first site r at which its intersection with the restricted set disagrees. The intersection lies in one depth-r cylinder of ν-mass 2^(−r), whereas the covering diameter is at least that separation. A singleton has zero ν-mass. The covering cost is thus at least ν of the covered intersection divided by λ₊+o(1). This gives the reverse inequality for the restricted sets, and then for every Borel subset by full measure of their union. Partition further into cylinders of uniformly shrinking diameter: the upper and lower comparisons converge to the same integral of 1/|log Φ|, giving the formula.

## Reading the staircase

Let λ₀=−log a₀ and let D_r be the addresses whose first 1 is at absolute site r. The union of D_j for j≥r, with the all-zero tail, is a cylinder of exact ν-mass 2^(−r). Euler's root displacement estimate puts the entire D_r cluster at distance
```
(u²/|H'_0(a₀)|) exp(−λ₀ 2^r) · (1+o(1))
```
from a₀, uniformly within that cluster. All sufficiently near roots occur in these cylinders, since any earlier nonzero factor gives a uniformly positive offset at a₀. Consecutive clusters are disjoint for large r. By the measure formula, their cumulative inner mass from j≥r is (1+o(1))2^(−r)/λ₀. If η lands inside cluster r, the contained mass lies between the cumulative masses for r+1 and r, and log(1/η)=(1+o(1))λ₀2^r. If η lands between clusters r and r−1, the contained mass is the cumulative mass for r, and the logarithmic factor ranges between (1+o(1))λ₀2^(r−1) and (1+o(1))λ₀2^r. Radii immediately below and above whole clusters achieve the two extreme subsequences. The all-zero root itself has zero gauge measure.

The [guarded Ferrers address](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) separates position from occupied rank; [the first-hit carry ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) separates the initial crossing from the later path; [marked residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests using exact cylinder costs rather than comparing averaged errors. This is a metric law for synthetic phase roots, not a prime-gap estimate.
