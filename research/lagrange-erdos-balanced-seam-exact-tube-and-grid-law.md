# Exact tube and grid laws for the balanced dyadic carry seams

[Erdős's regular language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md), [Euler's accumulation coordinates](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md), and [Weil's leading tube law](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) identify a countable closed set with leading tube size 2ε log₂²(1/ε). Keeping exact gap lengths gives its entire tube function at small radii, including a nonconstant coefficient of ε log₂(1/ε).

Let S be the nonempty exactly balanced seams including 1, and K its closure. At depth m≥4 the seams are
```
1±3·2^(−m);
2^(−s)−3·2^(−m)           (1≤s≤m−4);
3/2−2^(−s)+3·2^(−m)       (2≤s≤m−4).
```
There are no others. The endpoints of K are 0 and 3/2. The lengths of the bounded complementary gaps in [0,3/2], with multiplicities, are
```
1/16                              once
3·2^(−5)                          twice
3·2^(−j), j≥6                    2j−9 times
5·2^(−j), j=4,5                  once each
5·2^(−j), j≥6                    twice each.
```
Within each ladder tower indexed by s, consecutive points have gaps 3·2^(−j) for j≥s+5. The left side supplies s≥1, the right s≥2, and the two towers at 1 each supply j≥5. Between consecutive towers the gap is 5·2^(−s−4), once from each side where its s is allowed. The isolated gaps from the middle pair of towers to their nearest outer towers are 5/16 and 1/16. The lengths sum to 3/2, as also follows from countability.

## Full tube law and logarithmic profile

Write r=2ε, A=floor(log₂(3/r)), B=floor(log₂(5/r)), and θ_j={log₂(j/r)}. For r sufficiently small that A,B≥6, the total Lebesgue length in R of the ε-neighborhood is
```
 |K_ε| / r =
   A²−8A+2B+11 +(2A−5)·2^θ_3 + 2·2^θ_5 .
```
In each gap the tube contributes min(r,g), with one additional exterior length r for the two endpoints. Truncate the two geometric tails at A and B in the displayed gap multiset; above A the first family's tail length is 3(2A−5)2^(−A), while above B the second's is 10·2^(−B). These sums give the identity. In particular, with L=log₂(1/ε),
```
 |K_ε| = 2ε [ L² + (2log₂3−2θ_3−8+2^(1+θ_3)) L + O(1) ].
```
The phase coefficient is continuous where it wraps, but is not constant. This is a Lebesgue tube count, not mass under the carry law.

## Half-open dyadic cells and transport

For every M≥4 exactly M²−2M+6 half-open dyadic cells of length 2^(−M) meet S. Exactly M²−M+6 meet K. In the S count, first keep all seams of depth ≤M and the seam 1, occupying M²−6M+11 distinct cells. For each left tower with s≤M−3 the deeper points add the two cells immediately below the anchor. The remaining left towers together add precisely cells 0,1,3 (in grid units). This gives 2M−3 additional left cells. On the right the count is 2M−5 by the same decomposition, using the two anchor cells on and immediately above the anchor when 2≤s≤M−3 and the three cells at offsets −4,−2,−1 from 3/2 for larger s. These additions do not meet shallower cells: on a named tower the first shallow offset is at least three grid units and adjacent tower ranges are disjoint even after rounding (the smallest towers are the explicitly listed cells). The two central towers add three more cells, as the cell starting at 1 was counted already. Passing to K adds the M−1 left anchor cells for s≤M−1 and the endpoint cell starting at 3/2; all smaller left anchors and all right anchors were already covered. In particular the closed-set cell count agrees exactly with |K_(2^(−M−1))|/2^(−M). Direct exact grid evaluation agrees through M=15.

For another measure, let ν_m be the uniform probability on the 2m−7 seams of depth exactly m≥5. Then
```
 W₁(ν_m,(δ₀+δ_(3/2))/2)
     = [11/4−(6m+8)2^(−m)]/(2m−7).
```
The monotone transport sends all m−4 left points to 0, half of the first central point 1−3·2^(−m) to 0, and the rest to 3/2. The sum of left distances is 1−(3m+4)2^(−m); the sum of all other right distances before splitting a central point is 3/2−(3m+1)2^(−m). Splitting adds 1/4−3·2^(−m), giving the formula.

These are exact consequences of the shared omission-host reference model, not bounds on the unrestricted Erdős problems.
