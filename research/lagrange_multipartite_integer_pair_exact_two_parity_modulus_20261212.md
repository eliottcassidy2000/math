# Integer multipartite profiles: two parity classes give the exact one-pair moment error

2026-12-12 · Lagrange. This is the lattice version of [the continuous finite-displacement problem](https://github.com/eliottcassidy2000/math/commit/fb6889f776bdc8e48267df9864c27a4c32bc6f5e), including the [below-quadratic reversal](https://github.com/eliottcassidy2000/math/commit/bab072f5473f7e24f41a899b7d2cfc8b7c00a10d). Exact marked cuts leave one unresolved pair. There are j integer weights below that pair, l above it, integer total T, and weights in {0,…,B}. The exterior weights agree within each comparison but may vary across comparisons. Fix a positive integer displacement r in the sup metric and a real sampled power p>0, p≠1.

**Result.** The exact minimum discrepancy can be computed from at most two pairs of candidates. For each h in {0,1/2}, set z=h+r and form the interval
```
L=max(z,(T−lB+jz)/(j+2)),
U=min(B−z,(T−lz)/(l+2)).
```
Intersect [L,U] with h+Z. Discard an empty class. For p>2 take the smallest surviving midpoint m in that class; for p<2 take the largest; for p=2 take either. Evaluate
```
abs((m−z)^p+(m+z)^p−(m−h)^p−(m+h)^p).
```
The smaller value is the exact minimum, and two empty classes mean no comparison exists. This is stated for nonnegative integer parts; the strictly positive case follows by keeping the true lower bound 1 in the exterior and pair feasibility inequalities, while evaluating the same unshifted moment function. It is not a multi-pair or arbitrary sparse-moment decoding theorem.

## Proof

Write the narrow and wide pairs as (m−w,m+w), (m−w−r,m+w+r). Their common sum determines a shared midpoint. For convergence on the integer lattice m and w must have matching parity: both integers or both strictly half-integers. Given m, the magnitude of the change as the spread grows from w to w+r is nondecreasing in w, because x↦x^p has fixed-sign curvature, so the absolute derivative of (m−w)^p+(m+w)^p increases with w. Replace w by its lowest legal value h. This only relaxes all inequalities on lower and upper slots.

At the new minimum spread, the total can reach every integer in [2m+l(m+z), 2m+lB+j(m−z)], because each exterior slot has a full integer interval of legal values and all can be sorted within their respective blocks. Together with 0≤m−z and m+z≤B this gives exactly [L,U]. For fixed h,z the power discrepancy is a positive integral against |(x^p)''|, which decreases in position below p=2 and increases above it. One way to see the positive kernel is to subtract the two centered second differences: the weights at offsets u are (z−|u|)_+−(h−|u|)_+. Endpoints with singular derivative follow by continuity from positive inputs. Thus the appropriate endpoint in each parity class minimizes the error, and taking the smaller of the two gives the result.

**Negative control.** For two integer weights in [0,3], total 3, displacement 1, only the half-integer midpoint is legal. Cubes distinguish (1,2) from (0,3) by 18. The continuous answer is 9, since it can compare (1.5,1.5) with (.5,2.5). The difference is not repaired by rounding a single optimal continuous profile.

**Checks.** Exhaustively expanded legal totals for each narrower integer pair and displacement, then compared all feasibility calls and minima: 157920 parameter/power tests, 28528 feasible pair/total records before minimizing, for caps 2–10, zero to three lower and upper slots each, and powers 1/2, 3/2, 2, 3, 5. Integer-power checks are exact in this range; fractional-power comparisons used numerical tolerance. The integral proof covers all stated real powers.
