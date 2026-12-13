# No 50-error additive seam on 32 rows, and at least 216 errors on 64 rows

For unrestricted covector maps on 32 additive binary addresses, the [exact minimum is 48](https://github.com/eliottcassidy2000/math/commit/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111). Any nonoptimal assignment in fact has **at least 52** bad comparisons. Combining this gap with the [rigid-hyperplane cross-cost](https://github.com/eliottcassidy2000/math/commit/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718) gives the unrestricted interval **216–224** on 64 rows, and a uniform lower density 216/2016=3/28 in every dimension at least six.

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

If a 64-row assignment has an optimal 32-row hyperplane, the rigid-hyperplane cross-cost gives at least 224 errors in total. Otherwise every one of the 126 affine hyperplanes has at least 52 errors. Each edge lies in 31 such hyperplanes, so 31 B>=126·52 and B>=212. We can also exclude equality at 212 by directional parity. Label the number of bad pairs in nonzero direction d by m_d, setting m_0=0. For each nonzero normal h let S_h count bad pairs internal to the two h-hyperplanes, so S_h=104+epsilon_h, epsilon_h>=0, and Σ epsilon_h = 31·212−63·104=20. The direction Fourier transform is 2S_h−212 at h≠0 and 212 at zero. Inverting it gives, for d≠0,
```
64 m_d = 216 + 2 Σ_(h≠0) epsilon_h (-1)^(h·d).
```
It follows that m_d is either 3 or 4, because the right side is between 176 and 256. Summing over 63 directions gives 23 directions with four errors and 40 with three. But the parity of m_d is (Σ_i l_i)(d): summing 1+(l_i+l_(i+d))(d) once per pair uses each covector once and adds the even constant 32. A linear functional is odd on zero or 32 directions, not 40. Thus 212 is impossible and the total is even, so B>=214. This uses the same directional parity mechanism as the [earlier 204 exclusion](https://github.com/eliottcassidy2000/math/commit/ed89f3a6407b30ffb6fd2eaceb2850b67fb73f5c).

The three-bit pullback gives the upper value 224. Finally restriction to any affine six-flat gives a valid 64-row additive assignment, after restricting the row covectors to its direction space. Averaging those flats reads the exact global edge density by affine transitivity and at the above intermediate stage gives 107/1008. No translation-invariance or polynomial degree assumption is needed.

## The 214 case fails by a residual code

Suppose B=214 and put a(h)=(S_h−104)/2, a nonnegative integer since the internal counts on both 32-row hyperplanes are even. There are 41 units of a in total: (31·214−63·104)/2=41. Make a binary linear code whose generator matrix has a(h) copies of each nonzero column h. For the word indexed by d, write w(d) for its weight. Fourier inversion now gives
```
64 m_d = 220 + 4 (41−2w(d)) = 384−8w(d)      (d≠0).
```
Thus m_d=6−w(d)/8 and every w(d) is divisible by eight. Directional parity says w(d) mod 16 is eight times a single linear functional of d. If that functional is nonzero, append eight copies of its representing column; otherwise append nothing. This gives a 16-divisible code with no zero columns, of length 41 or 49.

Neither length is possible, by the [same residual operation that excluded 206 with a different baseline](https://github.com/eliottcassidy2000/translations/commit/47e722fe931c94fc66ec16410135d0bf0782183d). Puncturing on the support of a weight-w codeword halves the guaranteed divisibility, since the surviving weight of x is (wt(x)+wt(x+c)−w)/2. Nonzero columns stay nonzero, so the average word weight at each stage is half the length. At length 41 the maximum weight must be 32, leaving a length-nine 8-divisible code; its weight-eight word leaves a length-one 4-divisible code, impossible. At length 49, maximum weight 48 immediately leaves impossible length one. Otherwise the maximum is 32, leaving length 17 and divisibility eight; it must have a weight-sixteen word, again leaving length one and divisibility four.

Therefore B cannot be 214. The unrestricted **64-row interval is 216–224**, with universal density floor 216/2016=3/28 from affine six-flat averaging.
