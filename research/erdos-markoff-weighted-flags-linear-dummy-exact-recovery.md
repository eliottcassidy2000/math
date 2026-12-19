# One linear variable repairs the weighted triangular flag oracle

This extends the [weighted-flag kernel and mixed-radix decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/578c82d5163333e7def6d939caed47fe3294ca1a/abstract-concepts/markoff-hurwitz-weighted-flag-kernel-and-mixed-radix.md). For diagonal equations with nonzero right-hand side and no mixed term, the weighted scalar flags can lose the affine count even with all orders. If allowed to add and move **one new linear variable with a nonzero coefficient**, n−1 extra scalar reads after the original flags recover the *entire* support profile. No restrictions on the hidden positive exponents, fiber sizes, or field size are needed. This is about the stated augmented oracle, not an algorithm that counts roots of an arbitrary coefficient-given equation.

## Complementary support reads

Normalize the right-hand side to 1 and write the diagonal left side as F(y). Let U(S) be the exact-support count on the original named coordinates, with U(empty)=0. For the enlarged equation F(y)+z=1, the exact-support counts are
```
U_plus(S)       = U(S),
U_plus(S + {z}) = (q−1)^|S| − U(S).
```
In the latter case, every point on the torus of S determines one z, and it is excluded exactly if z=0. All augmented scalars are read by the same product-triangular substitution as the original: for a coordinate order, the j-th diagonal variable is the product of the first j triangular variables. On each prefix torus this is invertible; at the first zero the suffix is killed and the trailing free variables account for its weight. In particular the new variable does not require a zero coefficient or an illegal term in the diagonal subfamily.

Fix an original order and write S_j for its j-prefix, U_j=U(S_j). Let W be the original scalar and W_j the augmented scalar with z inserted after j original coordinates (j=0 means first). For total dimension n+1, the weight of prefix j<n+1 is q^(n−j); the full support has weight 1. Two adjacent insertions differ only at prefix j where it contains z in one order and the new original coordinate in the other:
```
W_(j−1) − W_j = q^(n−j) [(q−1)^(j−1) − U_(j−1) − U_j]
for 1 <= j <= n.
```
Also W_0=q^n−W. A direct check: with z first the corresponding triangular left side is z times the original left side in the remaining n variables, so there is exactly one z for each remaining assignment for which that left side is nonzero.

Thus query W_1,…,W_(n−1), obtaining U_1,…,U_(n−1) successively by upward substitution. Recover U_n from W, where its coefficient is one. Original adjacent transpositions give all differences between neighboring j-subsets on the Johnson graph, as in the [original kernel calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/578c82d5163333e7def6d939caed47fe3294ca1a/abstract-concepts/markoff-hurwitz-weighted-flag-kernel-and-mixed-radix.md#exact-information-loss-of-all-orders). One recovered j-prefix anchors every rank, so all U(S), and their sum, follow.

## Sharp scope and checks

For arbitrary rational support profiles the original read has kernel of dimension n−1. Every augmented flag with this probe is affine-linear in the original profile by the complement formula. Fewer than n−1 extra scalars cannot recover the whole profile, even with adaptive choice: take a nonzero vector in the joint kernel along the transcript for the zero profile. This lower bound does not automatically apply to actual finite-field root profiles, nor does it assert that reconstructing only their sum necessarily takes n−1 extra queries.

Over F₅, the original all-order collision y₁+y₂=1 versus y₁⁴+y₂⁴=1 gives W=4 in both orders. Both W₀ values are 21. Inserting z between the two variables gives respectively 21 and 36 and recovers original affine counts 5 and 8. More generally direct triangular evaluation and the decoder agreed on 84 boards: q in {3,5,7,11}, n=2,3,4, s=1,…,7, with zero-based position i taking coefficient 1+[(i+5)s+3i²] mod(q−1) (the modulus applies inside the addition of 1), and exponent 1+[(i+2)3s+i²] mod(q−1).

The archivally familiar move is [the marked staircase first difference](https://github.com/eliottcassidy2000/math/blob/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1/01-canon/theorems/THM-442-pfaffian-translator-IE-tiling-third-difference-and-maxH-minimal-pfaffian.md): differencing two near-identical reads isolates a named prefix. Here the linear-variable complement gives an anchored recurrence rather than a rank-by-rank unknown constant.
