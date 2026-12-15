# Exact erasure geometry of Petersen's ten face reports

Use [Hadamard's six-pentagon reconstruction](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md). Index the ten reported faces by the edges of K5 in lexicographic order. Their incidence rows on six labels are
```
356 245 126 134 146 234 125 135 236 456
```
Call the ten-by-six matrix M. Distances below are between distinct report words, so the intrinsic ternary kernel is quotiented before counting recovery.

| Coefficients | Minimum number of differing reports | Exactly which smallest erased face sets defeat recovery |
| --- | --- | --- |
| mod 2^k, k≥1 | 3 | The 10 ordinary K5 triangles |
| mod 3, up to the common offset | 5 | The 6 chosen Petersen pentagons and one A5 orbit of 30 path-plus-isolated-vertex erasures |
| mod 3^k, k≥2, observable quotient | 4 | The 15 K5 four-cycles, the 10 disjoint triangle-plus-edge sets, and the 5 K5 stars |
| mod p^k for p≥5, or over Q | 4 | The 15 K5 four-cycles and the 10 disjoint triangle-plus-edge sets |

The path-plus-isolated representative is {01,03,04,12,13}, inducing a four-vertex path plus an isolated vertex in Petersen. There is a second handed orbit of such paths which does **not** defeat recovery in this chart. Ternary direct reports correct two wrong whole-face reports at the first digit, but only one at depth two: reading a new common-offset mode enlarges the divided image and lowers its worst-case report distance. This differs from the Gram compression defect at 5. The criterion with f wrong reports and h flagged erasures is precisely 2f+h below the distance.

## Certificate and lifting

The adjoining replay computes all 210 maximal minors of M. Absolute values and counts are 0:25, 3:120, 6:60, 9:5. For p≥5 only zero minors fail, yielding the two named K5 types; every seven-face bank contains a nonzero maximal minor. For the binary and mod-3 charts, reduce the remaining face rows directly. In particular the mod-3 rank-five test exhausts all five- and six-face banks. The replay tests the 30-member oriented orbit by acting on the representative with even permutations of the five labels, rather than treating all paths with the same degree sequence alike.

Now let L be the first five incidence columns followed by the all-ones column. The integral identity is
```
M X = L · (X1−X6, X2−X6, X3−X6, X4−X6, X5−X6, 3X6).
```
Each maximal minor of L is the corresponding minor of M divided by 3. L is injective mod 3; the report kernel at level 3^k consists precisely of common translations by a multiple of 3^(k−1). For saturated L, the new singular six-face banks mod 3 are exactly the five with M-minor of magnitude 9, whose erased complements are the K5 stars. All seven-face banks are full rank in this chart.

For an integral matrix of full column rank modulo p, any nonzero word modulo p^k can be divided by the smallest valuation of its coefficient vector and reduced mod p. The resulting nonzero field word has support contained in the original support. Conversely multiply any field coefficient vector by p^(k−1) to realize exactly its support at the top digit. At 3^k with k≥2 the top-digit construction respects the demand that the sixth coefficient in L be divisible by 3. Therefore the field support certificate for L is the literal prime-power support certificate for M. At k=1 that sixth coefficient is zero, explaining the exceptional distance five.

Archive imports: [Frobenius shadow vs signed energy](https://github.com/eliottcassidy2000/math/commit/d2b3e3c8) suggests testing the face data before contraction; [local density vs global height](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026) distinguishes finite response recovery from a global arithmetic section; [overlap trace](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivates dividing the saturated column before reducing.
