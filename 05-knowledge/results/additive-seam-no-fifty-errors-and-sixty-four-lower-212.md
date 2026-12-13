# No 50-error additive seam on 32 rows, and at least 212 errors on 64 rows

For unrestricted covector maps on 32 additive binary addresses, the [exact minimum is 48](https://github.com/eliottcassidy2000/math/commit/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111). Any nonoptimal assignment in fact has **at least 52** bad comparisons. Combining this gap with the [rigid-hyperplane cross-cost](https://github.com/eliottcassidy2000/math/commit/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718) gives the unrestricted interval **212–224** on 64 rows, and a uniform lower density 212/2016=53/504 in every dimension at least six.

## Rule out 50 on a 32-row flat

First, no assignment with at most 50 errors has a good clique of size at least nine. The 32-row proof already ruled out size eleven and priced a size-ten clique at 58 errors. For a largest size-nine clique, use its hyperbolic-plane complement from that proof. Let k count outside vertices with just one bad edge to the clique. The crossing contributes at least 46−k and the 23 outside vertices contribute at least 19 by Turán. At cost at most 50, k>=15. A single-hit vertex has one of the two singular offsets r,s, each used at most nine times (once per anchor). If k>=15 the product of their two counts is at least 6·9, so the single-hit vertices have at least 6·9−9=45 bad comparisons among themselves, excluding same-anchor pairs. In addition 46−k>=28 crossing edges are bad. Contradiction.

Suppose there are exactly 50 bad edges. The good comparison graph is K9-free, and has only two fewer good edges than the balanced eight-partite Turán graph on 32 vertices. [Brouwer's exact nonpartite gap (Kang–Pikhurko, Theorem 1)](https://matstud.org.ua/texts/2005/24_1_012_020.pdf) shows the good graph is eight-partite: a non-eight-partite K9-free graph here loses at least floor(32/8)−1=3 from the Turán count. Let its eight class sizes be n_i. The number of mandatory bad edges inside classes is 48+(1/2)Σ(n_i−4)^2. Only three values can occur.

* **48 within, 2 cross:** all classes have size four. The within-class graph makes all 32 bad degrees odd. Two distinct extra edges toggle the parity at two or four vertices, giving 30 or 28 odd degrees.
* **49 within, 1 cross:** the class sizes change from all four by one moving up to five and one down to three. There are 24 odd degrees before the cross edge and between 22 and 26 afterwards.
* **50 within, no cross:** the class sizes are 3,3,4,4,4,4,5,5. Pick one representative of each of the eight good classes. A five-point bad block is impossible: its differences from its representative are mutually orthogonal singular vectors in the orthogonal complement of a six-dimensional nonsingular span of good-clique differences, by the one-hit argument of the 32-row proof. That complement has dimension four and hence totally singular dimension at most two. Five points cannot fit in an affine coset of such a subspace.

The first two cases violate a separate parity law: the bad-degree parities are an affine function of the binary address, so the number of odd degrees is 0,16 or 32. Explicitly, if l_i is the row covector, summing the bad bits 1+(l_i+l_j)(i+j) over j≠i gives
```
deg_bad(i) = 1 + (Σ_j l_j)(i) + Σ_j l_j(j)   (mod 2).
```
Thus 50 is impossible. The total error count on any affine flat of dimension at least two is even: each row sees all nonzero directions once, whose XOR is zero, and the number of possible comparisons is even. So neither 49 nor 51 can occur.

## Pass to 64 and beyond

If a 64-row assignment has an optimal 32-row hyperplane, the rigid-hyperplane cross-cost gives at least 224 errors in total. Otherwise every one of the 126 affine hyperplanes has at least 52 errors. Each edge lies in 31 such hyperplanes, so 31 B>=126·52 and B>=212. The three-bit pullback gives the upper value 224. Finally restriction to any affine six-flat gives a valid 64-row additive assignment, after restricting the row covectors to its direction space. Averaging those flats reads the exact global edge density by affine transitivity and gives the claimed 53/504 floor. No translation-invariance or polynomial degree assumption is needed.
