# One Hamilton count with a sharp zero guard

The [two-count triangle-tower decoder](https://github.com/eliottcassidy2000/math/commit/42d5487ac65a2c3ac5d758683cdccf31b69d74b8) reads the entire prefix at the original scale. If only one ordinary count is allowed, append a guard of k−1 zero triangles to a k-bit word. The single count of the resulting tournament determines the entire word, including leading zeros. For arbitrary binary words, k−1 is exactly the minimum *uniform all-zero guard length* when k≥12. This is not a lower bound for other guard patterns or other one-count encodings.

Use the earlier notation N(b)=H(b)/3^(k−2) and B=Σ_i b_i4^(k−i). Let w be the number of ones, a the number of adjacent 11 pairs, and S=Σ_(i<j)4^(j−i−1)b_i(3−b_j). The boundary-run formula gives, for L≥1,
```
N(b0^L) = 9·4^L B + 9 E(b),
E(b) = 1 + w − a/9 + S − B.
```
The extra terms in S from the guard are (4^L−1)B; the terminal −3b_k term disappears, and the guard adds no adjacent 11 pair. Since 0≤S≤B−w and 0≤a≤w, one has 1−B≤E(b)≤1.

At L=k−1, y=N(b0^L)/(9·4^L) therefore satisfies B−4/3<y≤B+4^(−L), using B≤(4^k−1)/3. At most two consecutive integers B can fit, and one discards candidates without base-four digits all 0 or 1. If both surviving values are consecutive, their words differ only in the last bit. If P is their common (k−1)-bit prefix and e its last bit, changing that final payload bit from 0 to 1 changes the normalized count by
```
9(4^L−V(P))−e,   V(P)=Σ_(i=1)^(k−1) 4^(k−1−i)P_i .
```
This follows by taking the last-bit difference of the boundary-run formula, including the zero guard contributions. It is strictly positive at L=k−1 since V(P)≤(4^(k−1)−1)/3. Evaluating the count on those at most two candidates completes an exact decoder.

For sharpness at 1≤L≤k−2, choose the common prefix to have a single 1 at position k−1−L (one-based). Then V(P)=4^L and e=0, so the two final bits give equal counts even after the specified guard. At L=0 use the archived collision 100110011101 versus 101110100011. Prepending arbitrarily many zeros does not change the normalized count by the formula, so this supplies an unpadded collision at every k≥12. The shorter positive-guard collision at L=k−2 even has first bit 1 in both words.

For the row-major Rule 30 prefix the first bit is 1, so the padded tournament is strong. It has 6k−2 vertices; the order identifies k and the needed Hamilton-count normalization. This is a different space/observation tradeoff from retaining two consecutive counts on the original triangle tower. It does not assert that the padded tournaments are a nested tower or modify the lean clock/data encoding.

Exact replay evaluated the original boundary-run formula on all 4,092 words of lengths 2,…,11 with guards of length k−1, verifying injectivity, and checked 74 explicit shorter-guard or unpadded collision instances.
