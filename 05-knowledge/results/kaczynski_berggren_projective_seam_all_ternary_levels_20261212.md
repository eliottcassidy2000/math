# The 27 projective break is the first member of an exact Moore-cover census

[Gauss's complementary-chart calculation](./gauss_collatz27_projective_seam_elliptic_tournament_gram_20261212.md) found the nine extra projective points at modulus 27 split as 3+3+1+1+1. The full ternary tower has a closed law. The underlying unipotent projective map is x->x+2 on the affine chart and y->y/(1+2y) on its complementary chart, where y=1/x and the latter register consists of y divisible by 3. This is the Berggren transport, not the marked Collatz division.

For R=Z/(3^h), a projective point is uniquely (x:1) with x in R or (1:y) with y in 3R. The affine chart is one C_(3^h). On the complementary chart the jth iterate is y/(1+2jy). If s=v3(y)≥1, the exact return condition is
```
j y² = 0 mod 3^h,
```
because the displayed denominator is a unit. Thus the orbit length is 3^max(0,h−2s). For each s with 1≤s<h/2 there are 2·3^(h−s−1) sites on this level, or exactly **2·3^(s−1)** cycles of length 3^(h−2s). The entire fixed part is y∈3^ceil(h/2)R, of cardinality **3^floor(h/2)**. The long affine cycle is counted separately. The counts exhaust the 3^(h−1) complementary sites by the valuation partition.

Hence the complementary chart stays fixed through h=2, becomes two three-cycles and three fixed points at h=3, and at h=4 becomes two nine-cycles and nine fixed points. At h=5 it has two 27-cycles, six three-cycles and nine fixed points. At any nonfixed orbit, a lift of a point of valuation s to the next ternary level has the same s, and each such cycle is covered by **one** cycle with degree three: all its 3L lifts belong to the orbit of any one. A fixed patch splits differently, with motion born exactly when the precision first exceeds twice its depth. This is a uniform geometric replacement for the one-size coincidence.

As a Collatz comparison, the inverse affine clock x->4x+1 has the one large cycle at every scale but does not inherit this entire projective seam. The first motion of the Berggren complement is quadratic in its local coordinate: the depth is doubled. In the Collatz inverse circle, the first motion is a unit translation in the phase coordinate. The two charts can therefore use the same ordinary C27 and yet predict different lift laws.
