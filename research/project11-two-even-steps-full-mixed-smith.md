# Two twice-unit translation steps: full mixed Smith list by runs

[Shannon's mixed binary comparison](https://github.com/eliottcassidy2000/math/blob/b87a6f21c1a9da96f6efcfc29ddf8bfd4c1fbb15/research/shannon-project11-mixed-binary-translation-smith.md) has an inverse formula for the largest Smith factor and a path matching for the full list when there is one even step of valuation one. When there are **two** such steps, matching alone fails, but all cancellation is still explicit: a block of ℓ consecutive shifted matches contributes the integer ℓ+1.

On degree <N use any number a of odd steps and exactly two steps of valuation one. Strip unit factors as in Shannon's proof, so the operator is T^r(2+T)^2, r=a+2, in the monic falling factorial basis. Write m=N−r>0. The nonzero square block factors over Q as row weights 1/i!, column weights (r+j)!, and the upper triangular band matrix (2I+J)^2. For an ordered row set I and column set J of equal length d, write e_t=j_t−i_t.

**Exact minor.** If some e_t is outside {0,1,2}, the minor is zero. Otherwise split the e_t=1 positions into maximal runs, breaking whenever a successive position is not e=1 or its row index is not one higher. With these run lengths ℓ, the minor equals
```
[∏_t (r+j_t)!/i_t!] · 2^(2d−Σ e_t) · ∏_runs (ℓ+1).
```
In particular its exact valuation is the sum of the usual factorial and power-of-two edge costs plus v₂(ℓ+1) on each run. No unit or sign of an unknown minor needs to be tested.

## Why all cycles collapse to consecutive runs

Remove the rational factorial row and column weights, and pull the common power of two out of each determinant term. What remains is a minor of the Toeplitz matrix with diagonals (1,2,1). If j_t<i_t, the first t columns can match at most t−1 rows. If j_t>i_t+2, the last d−t+1 columns can match at most d−t rows. These are the two vanishing cases.

For e_t=0 the lower-left block after cut t is zero, and row t in the leading block has only its diagonal 1. Thus that position splits the determinant into the portions before and after, with factor one. For e_t=2 the upper-right block across the cut before t is zero, and row t in the trailing block has only its diagonal 1; it likewise splits. In a surviving sequence of e_t=1 positions the block is tridiagonal: diagonal 2, adjacent entries 1 only when the row indices are consecutive, and all more distant entries zero. A gap splits the block. For the consecutive tridiagonal block, determinants obey B_ℓ=2B_(ℓ−1)−B_(ℓ−2) with B₀=1,B₁=2, giving B_ℓ=ℓ+1. This is where matching minima alone would miss cancellation.

## A full finite dynamic program

Take the minimum valuation over all d-by-d minors and difference consecutive minima to get the Smith valuations. Compute those minima by reading ordered pairs (i,j) with j−i in {0,1,2}, appending only pairs strictly increasing in both indices. A state keeps the last pair, the number selected and the length of its unfinished e=1 run, or zero. Add the factorial/power cost of each appended pair; when the run closes, add v₂(ℓ+1). At the end charge the last run. This is a finite min-plus algorithm with O(m³) states and O(m⁴) elementary operations by direct transitions. It does not need to expand any determinant.

Checked the formula against 4,699 ordinary Toeplitz minors of block sizes one through seven. For two valuation-one steps without odd steps, the lists at N=4,5,6 are (3,3), (3,3,4), (3,3,4,4). This statement is for ordinary integral polynomials over Z₂. The arithmetic run correction is not a construction of higher Witt gluing.

The [two-Jordan Pascal comparison](https://github.com/eliottcassidy2000/math/blob/2ce0386602f1410d3408b8ad61327011f32c8eeb/05-knowledge/results/shannon-witt-two-jordan-pascal-smith-20261220.md) retains the off-diagonal term when scalar weights lose it. [Wired tensor square and hexagon constraints](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) give another finite setting where cycles change the local matching cost. [Residue-tree Smith precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) similarly needs the stage ordering, not just the determinant valuation.
