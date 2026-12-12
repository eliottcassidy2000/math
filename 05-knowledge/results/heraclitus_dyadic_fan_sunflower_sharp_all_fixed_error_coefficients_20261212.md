# The sunflower coefficient is sharp for every fixed one-bit error budget on prime-Mersenne orders

Use the original cyclic-interval fan frame, with n old ports. At the single orientation digit, an old difference is a binary symmetric zero-diagonal Eulerian graph M (zero row sums); the extra fan bank has a fingerprint w_v at each original port, and its old-to-extra differences are MW. Extra-to-extra differences are WᵀMW. All such Eulerian old differences can be realized by two regular tournaments, by orienting the support and its complement separately along Euler circuits. This is the model in the [sunflower lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663febb05) and the [legal finite-field moment banks](https://github.com/eliottcassidy2000/math/commit/462ba9ac9b46065986b25eda0fd427805f1d10ee).

**Theorem.** For any fixed e≥2 put t=floor(sqrt(2e/3)). The first-order exact asymptotic count of extra legal fans correcting e wrong binary reads, on n=2^k−1 for sufficiently large prime k, is
```
r_e(n) = t log₂ n + O_e(log log n).
```
For t=1 or t=2 the proof works for every k≥3, not just prime k (in the asymptotic range of those orders). The lower bound t log₂ n−O_e(1) applies to all odd orders in the frame and permits extra-to-extra reads. The upper bound does not use them. In particular the coefficient is two for **six through thirteen** errors and three for **fourteen through twenty-three**. This is a single-digit result, not the exact-valued probe model.

## The sharp invisible-graph lemma

Assume the fingerprints have no nonempty **even** zero-XOR set of size ≤2t. Let H be the nonisolated vertices of a nonzero invisible M (so MW=0), and h=|H|. Each degree in M is positive and even, so invisibility at that row implies it is at least 2t+2.

For v∈H let C_v be its closed neighborhood in the **complement** of M on H: v itself and its nonneighbors. This is the complement, in H, of its M-neighborhood. Consequently every C_v has the *same* XOR, namely the XOR of all H. Also |C_v|=h−deg_M(v) has parity h, independent of v, and is at most h−2t−2.

If h≤3t+2, all the C_v have size at most t. The symmetric difference of any two is even, has XOR zero, and has size ≤2t. Thus it is empty. But if all C_v are the same set, they contain every v∈H and hence equal H, contrary to the positive degrees. Therefore h≥3t+3, and the number of changed old reads is at least
```
h(2t+2)/2 ≥ 3(t+1)².
```

This bound also gives an equality classification. If there are exactly 3(t+1)² edges, then h=3t+3 and all degrees are 2t+2, so every C_v has size t+1. Two C_v that intersect must be equal: their symmetric difference has size ≤2t. Distinct C_v are therefore disjoint blocks. Since each contains its root, the closed neighborhoods are exactly the three cliques of the complement. Thus M is **K_(t+1,t+1,t+1)** with equal fingerprint XOR on the three parts. Conversely those equal XORs hide that complete tripartite graph. This includes the octahedron as t=1 and the three-triple switch geometry as t=2; it does not identify the corresponding tournament sign or doubly regular spectral problems.

## Legal bank and distance

For n=2^k−1 and fixed t, use the cited legal balanced physical labels x^j, j=1,3,…,2t−1, with x running around the nonzero field elements in the cyclic order of the physical frame. For sufficiently large prime k each of those powers permutes the field's nonzero elements. Encode each in an injective systematic binary code of length k+O_e(log k) having minimum distance ≥e−1; take all physical coordinates as nonzero linear forms and complement to make their fan sizes legal. The two-tap change of frame turns these labels into the encoded fingerprints (1+g^j)x^j up to one common index shift (and irrelevant global constants), with nonzero multipliers. For each even set of size s≤2t, a vanishing XOR would give the indicated odd power sums zero; squaring gives the remaining power sums 1,…,2t−1 and parity gives p₀=0. The Vandermonde system is invertible on s distinct field elements, contradicting an all-ones weight vector. For t=1 the one field coordinate works for all k≥3; for t=2 use x and x^(−1), both always permutations, and pair sum plus inverse sum determines an unordered pair (their quotient is the product). In particular these latter blocks exclude vanishing even sets of sizes two and four.

Any competing M with more than 2e old edges is already distinguishable. For one with at most 2e, by t=floor(sqrt(2e/3)) we have 2e<3(t+1)². The lemma forces some nonzero MW row. That row is an element of the direct sum of the binary codes (its neighbor set is even, so added constants cancel), so it activates at least e−1 columns. Each such column has positive even weight because 1ᵀM=0; hence there are at least 2(e−1) changed cross reads. A nonzero Eulerian old graph has at least three edges, so in total the distance is at least 2e+1. This is enough for arbitrary e-error correction. The number of extra fans is t k+O_e(log k).

For the lower bound, a monochromatic three-sunflower of t-subsets under fingerprint XOR gives three equal-XOR petals of size ≤t, hence a hidden complete tripartite graph of at most 3t²≤2e edges, seen by neither of the extra blocks. The sunflower-free size bound per XOR class is at most 2^t t!, so 2^r≥binom(n,t)/(2^t t!). This is t log₂ n−O_e(1). Thus the two ends now meet at every fixed error budget in the stated order family. Finding equally efficient physically legal banks at arbitrary odd orders remains separate.
