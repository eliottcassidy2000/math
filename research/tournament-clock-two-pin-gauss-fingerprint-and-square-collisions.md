# The unbiased two-pin positional fingerprint is a binary quadratic form

The [baseline two-pin read](https://github.com/eliottcassidy2000/math/blob/97537bd96e27c6d68e6def9e9ef19aa081018e40/research/tournament-clock-two-pin-baseline-and-cost-coded-identification.md) gets a speed-independent label marker from the coefficient of λ. At uniform costs and symmetric unit rates this marker has an exact Gauss-circle geometry, including explicit non-reflection collisions on every sufficiently large square path size.

Take N compressed sites, so there are N−1 bonds. For pin labels i<j put
```
 t = |i+j−N|,      q=j−i−1.
```
The pair (t,q) determines the pin labels up to reflection. Its exact domain is t,q≥0, t+q≤N−3, and t+q≡N−1 (mod 2): the first two conditions put both pins inside the ends, while the last makes i,j integral. On this triangular marked wedge the zero-frequency read is equivalent to
```
 (N−2)t² + N q².
```
Thus a level set in the readout is exactly an elliptic lattice shell clipped by a Young staircase and a parity color. This is a label geometry, not an identification with the ordinary unweighted Gauss circle discrepancy or with the full scalar budget record.

## Exact calculation

For the unbiased Dirichlet path,
```
 G_ij = i(N−j)/N  (i≤j),
 h_i = (G1)_i = i(N−i)/2.
```
Deleting the two source coordinates changes the first inverse-budget coefficient from 1ᵀG1 by the deficit 2h_i+2h_j−G_ii−G_jj−2G_ij. Insert s=i+j and g=j−i. Then the deficit is
```
 (N−2)s − [(N−2)/(2N)] s² − g²/2 + g
 = N(N−2)/2 + 1/2 − [(N−2)t²+N q²]/(2N).
```
This uses neither a pole calculation nor the speeds. It explains why reflection gives a collision and why further collisions can occur on the same ellipse.

## Square sizes produce collisions in both parity classes

Let N=m². For odd m≥3 compare
```
 (t,q) = (0,(N−1)/2)    and    (m,(N−3)/2).
```
Both are admissible. Their squared q-difference is N−2, which cancels the increase of (N−2)m² in the other term. For even m≥4 compare
```
 (t,q) = (0,N/2+1)      and    (2m,N/2−3).
```
Their squared q-difference is 4(N−2), again exactly compensated. Since the t-values differ, neither case is a reflection. At N=9 the pair {2,7} collides with {4,8} (or its reflection {1,5}) in this coefficient alone. No choice of the two positive pin speeds can separate those labels using only this coefficient. Conversely the higher scalar moments may separate them; this is not a full-curve collision claim.

The [chord–disk Young staircase](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) uses a circle between radial and chord boundaries. Here the same geometric discipline comes from exact Green entries: forgetting the marked labels yields a single quadratic value, and a single value cannot recover a shell point. The unequal-cost encoding restores those labels by changing the read itself, not by assuming uniform shell counts.
