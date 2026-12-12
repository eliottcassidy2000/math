# Exact smooth CRT palette with one small nonsplit prime

The [k+1 lower-offset theorem](https://github.com/eliottcassidy2000/math/blob/d7f81e932d7f4b7caa576a5c8c3bba898e6ac693/05-knowledge/results/riemann_erdos1192_joint_nonsplit_lower_palette_rigidity_20261212.md) assumes that all primes have enough labels. For the same cubic with fixed nonzero-sum weights, consider smooth witnessing at one nonsplit prime p and k−1 further nonsplit primes, each at least
```
N = ceil(k p/(p−1)) = k+ceil(k/(p−1)).
```
Assume the primes are in the range of the nondegenerate-slice smooth-witness lemma of that theorem. Then **N** is the exact number of lower offsets needed across the prime bank. This permits p≤k. It is an exact smooth-palette statement and makes no assertion about singular rescue at a finite precision.

## Veto geometry

Write the lower translation as (a,b). For a target (s,t) its chart is degenerate when 3(t−b)=(s−a)². In the offset plane with coordinates (a,3b+a²), a target veto is thus a nonvertical affine line, of slope 2s and intercept 3t−s². Every such line occurs. A degenerate chart has no smooth witness: all solutions on a nonsplit degenerate conic have equal source coordinates mod p, hence the two lower gradients are dependent. Conversely a nondegenerate chart has at least one smooth height, and we can include independent vertical shifts by CRT to cover any specified target heights.

## Sharp lower and upper bounds

For n putative offsets, the p parallel lines of any fixed slope partition the marks modulo p, including multiplicity. Some target at p therefore vetoes at least ceil(n/p) offsets. If n−ceil(n/p)≤k−1, give each remaining offset to a separate other prime; at that prime choose a target line through its mark. At every index at least one prime vetoes the chart. Thus coverage requires n−ceil(n/p)≥k, equivalent to n≥N.

Conversely put the N marks at p on a single vertical line (all a equal), distributing the chart labels as evenly as possible among its p heights. At the other primes put all N marks on one vertical line with distinct heights. Choose a single integer list of pairs realizing all these simultaneous assignments by CRT, which is possible coordinate by coordinate. Each nonvertical target line kills at most ceil(N/p) charts at p and one chart at each other prime. At least one index therefore survives everywhere. Add the finite vertical options at each common index, for example by CRT taking all combinations of the local residue-height shifts. Pick a smooth witness once and lift in that chart to every exponent. Thus the lower-palette size, not the full menu size, is sharp.

## Several constrained primes: a density extension

For a bank S of small primes and ℓ further primes, average the residual chart count over independently chosen parallel veto classes at S. For any assignment of n marks, the expected survivor count is n∏_(p∈S)(1−1/p). If this quantity is less than ℓ+1, some target leaves at most ℓ charts and the remaining primes can veto them independently. Conversely, if n is a multiple of ∏_(p∈S)p, put the labels uniformly over the whole product of small-prime heights, with a constant first coordinate per prime, and use injective labels at the large primes (each of size at least n). Then the number of survivors after the small-prime vetoes is exactly that expectation for *every* target, and a common chart survives all primes whenever the expectation exceeds ℓ. Thus the averaging bound is sharp at those full-product sizes. The unresolved optimization between full-product sizes is a finite box-avoidance problem, separate from Hensel lifting.
