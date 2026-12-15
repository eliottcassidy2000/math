# A sharp collision correction at the moving three-quarter erasure seam

**PROVED in the independent binary-read-loss model.** Improve the upper bound in the [arbitrary-deficit rank recursion](https://github.com/eliottcassidy2000/each-problem/blob/52c816601c7366fa274f7bc854a8e29249e839c7/gilbreath/arbitrary-deficit-erasure-rank-recursion.md), using the [two-tier decomposition](https://github.com/eliottcassidy2000/math/blob/c282e0e946b8b2989c4189e6f6478f5954fb2a9e/research/gilbreath-two-tier-birthday-erasure-window.md), the atlas's [marked Pascal slices](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/pascal-erasure-extremizers-nested-slices.md), and the [colored loss limit](https://github.com/eliottcassidy2000/each-problem/blob/1bc78216869e54d8a57f9cf1d8515e481858caab/gilbreath/two-tier-birthday-colored-erasure-law.md). Here the first correction is uniform even when the offset grows, including offsets proportional to the bank.

Put Q=M/4, take width 3M/4−h with 1≤h≤Q, and erase independently at rate x=c/sqrt(M) for fixed c. Condition on no first-tier double losses within pairs modulo M/2. The remaining Q flags are independent with rate y=(2x/(1+x))². Their check columns are z^j mod (1+z)^h. Write K for the least power of two ≥h, r=Q/K. The Q columns consist of K distinct columns repeated r times: the period is exactly K by the binomial valuation of z^j−1 at z=1.

Let R be recovery conditional on the first tier. Then for growing h,
```
−log R = K binom(r,2) y² + O_c(K^(−2))
       = (Qy)²(1−K/Q)/(2K) + O_c(K^(−2)).
```
This gives the first constant, not just the inverse-offset order. In particular when K=Q, the inverse-offset term disappears altogether: the uniqueness of the physical color labels removes it.

**Proof and next correction.** Any duplicate erased column prevents recovery. Avoiding duplicates costs B^K, B=(1−y)^(r−1)(1+(r−1)y). Conditional on avoiding them, the distinct K columns are selected independently with probability p=ry/(1+(r−1)y). If h=K their matrix is invertible and R=B^K exactly. Otherwise write m=K/2, j=h−m, and J for the least power of two ≥j. Pair color labels i and i+m. Modulo (1+z)^m both columns are equal, and the m resulting distinct columns form a basis. A relation must therefore use whole pairs. The sum of the two paired columns is (1+z)^m z^i, so a relation among selected columns is exactly a relation among the residues z^i mod (1+z)^j at those i with both colors selected.

Each pair doubles independently with probability p². Zero or one double cannot fail; two doubles fail exactly when their indices agree modulo J. Define C=J binom(m/J,2), the number of such pairs. When m≥2, the remaining failure probability f (after eliminating duplicates) satisfies
```
0 ≤ f − C p^4 (1−p²)^(m−2) ≤ binom(m,3) p^6.
```
The displayed term is exact for outcomes with two doubles; the bound is the expected number of triples of doubles. In particular f=O_c(K^−2), since p≤Qy/K and Qy stays bounded. Also −K log B = K binom(r,2)y² + O(K(ry)^3) by Taylor expansion, uniformly as K grows. This proves the first assertion and isolates the next collision mechanism. 

**Hostile test.** For K=Q and h=Q/2+1, there are no duplicate physical columns at all, but the second strip has J=1 and fails on any two doubles. With m=Q/2 and p=y, this gives exact conditional success (1−y²)^m + m y² (1−y²)^(m−1), so 1−R ~ c^8/(8Q²) when c>0. At h=Q the same absence of duplicates yields R=1 instead. The difference is the residual check, not a change in the loss model.

The incoming carry is known and the sites are erased independently in this result. Neither assumption gives an arithmetic estimate on actual prime-gap heights.
