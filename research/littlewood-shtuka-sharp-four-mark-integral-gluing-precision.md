# Four integral interpolation marks hide arbitrarily many gluing bits

This extends the [four-mark seam example](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md). In a DVR fix ordered marks (0,d) and (u,v). On basis (1,T) modulo T(T−d), multiplication by (T−u)(T−v) is
```
[ uv        0           ]
[ d-u-v     (d-u)(d-v)  ].
```
The Smith exponents are (m,L−m), where L is the sum of the four cross-edge valuations and m is the minimum valuation of the three displayed entries. The second diagonal entry equals the first plus d(d−u−v); hence m=min(v_p(uv), v_p(d−u−v)). The second term is exactly the depth at which the sums of the two pairs disagree. Pairwise valuations give the determinant loss but miss this pair-sum comparison.

At p=2 put d=2^k (k≥2), u=2d and v=−d+2^j for any j≥k+2, including j=∞ (the perturbation zero). The six edge valuations, in order (inside left, inside right, then crosses row by row), are always (k,k,k+1,k,k,k+1). Both diagonals have valuation 2k+1, and the lower-left entry is −2^j. Consequently
```
(m,L−m) = (min(j,2k+1), 4k+2−min(j,2k+1)).
```
All these charts agree mod 2^(k+2). Yet their worst gluing exponents range over k distinct values from 2k+1 through 3k, an ambiguity of k−1 bits. The original examples are k=2, j=4 and 5. Even agreement mod 2^(2k) can miss one bit (compare j=2k to infinity). Mod 2^(2k+1) suffices on this entire family, so that threshold is sharp.

For p≥5 use d=p^k, u=2d, v=−d+p^j with j≥k+1 or infinity. Now all six edges have valuation k, both diagonals have valuation 2k, and the exponents are (min(j,2k),4k−min(j,2k)). Thus the effect does not require a dyadic valuation pattern or an extra marked vertex. Again the sharp precision is 2k. The marks are already rational p-adic integers, so unramified Frobenius fixes them; Frobenius stability on these charts cannot supply the missing information. This is a finite interpolation theorem, not a construction of the global shtuka.

For any ordered two-by-two chart with known six valuations, reading the roots modulo p^B suffices to recover both exponents, where B is the smaller of the two diagonal valuations: sum the two roots on each side mod p^B and count the matching digits until the first mismatch or the diagonal cap. One should not demand all digits needed to recover the resultant itself. This can be used as a small marked regression test for a deobfuscation: retaining all six valuations and the total product loss is strictly weaker than retaining the integral multiplication comparison.
