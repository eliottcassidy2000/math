# No pair of lattice rows beats the first two

The [two-row strip optimum](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md) also holds when the two positive integral levels can be chosen arbitrarily, **provided their labels are fixed on each asymptotic subsequence**, or range over any fixed finite set. Thus the bounded-row alternative in the [moving-chart theorem](./cauchy-projective-determinant-moving-chart-compactness.md) cannot improve the disk if at most two of its positive levels are occupied. The central line can add one direction without changing a lower bound at this scale.

Write j<k for the levels, a,b for their masses, and φ for Euler's totient. By the fixed-width variational formula of the two-row note, centered saturated slope intervals minimize the pair energy for given masses. (Riesz rearrangement with the kernels 1_{|s−t|≤r}, followed by filling each centered interval to its density cap, gives this simultaneously for all pairs.) For clarity, this reduction needs no horizontal confinement assumption; it applies to the optimum among arbitrarily spaced points in those fixed levels. Within-row contributions to the second coefficient are
```
a²[log(a j²/φ(j))−3/2] + b²[log(b k²/φ(k))−3/2].
```
The cross term is 2ab times E log|U−V| for independent centered uniforms of widths L=jk a/φ(j) and W=jk b/φ(k). The first two levels give cross widths (2a,2b) and within-row scale factors (1,4).

The absolute uniform difference is stochastically increasing in each width, and also under weak majorization of the two widths (increase their sum and increase their maximum). To see the latter, for sorted widths L≥W put S=L+W. The distribution function at t≥0 is 2t/L up to (L−W)/2, then 1−(S−2t)²/(4LW) up to S/2, then one. At fixed S increasing L decreases this function. Together with coordinatewise monotonicity (conditioning on the shorter uniform and averaging a centered unimodal interval probability) this gives weak majorization: first increase the maximum, then grow the smaller width if necessary; equivalently compare at fixed sum first when that is needed to keep the smaller width nonnegative.

* If j≥2, the cross widths are at least (2a,2b) coordinatewise, since φ(j)≤j and φ(k)≤k. Also k²/φ(k)≥4 for k≥3. The within and cross terms separately cannot improve on (1,2).
* If j=1, k≥3, and a≥b, the cross widths majorize (2a,2b): ka≥3a and the other width is at least b. The maximum is at least 2a, and the sum is at least 3a+b≥2a+2b. The within terms cannot improve, either.
* It remains to consider j=1, k≥3, b≥1/2. Set r=k/φ(k). The cross mean is at least log max(L,W)−1−log 2, by replacing the shorter uniform by a point at its center. Use max(L,W)≥√(kr ab); the diagonal and cross bounds together give
```
E ≥ a log a + b log b + b log(kr) −3/2 + ab(1−2log 2)
  ≥ −3/2 + (log(9/2))/2 −log 2 + (1−2log 2)/4
  = −1.537682… .
```
Here kr≥9/2, including k=3; the entropy term is bounded below by −log 2, and ab≤1/4. This is strictly above the first two levels' exact optimum −3/2+(2/3)log 2−(1/2)log 3≈−1.587208, hence also above the disk's −1.647030. Endpoint masses follow by continuity.

This closes every choice of two fixed rows, not all finite strips. Three positive levels are the first strip model still needing a distinct optimization. The energy comparison concerns the determinant model, not an arithmetic height estimate for absolute shtuka.
