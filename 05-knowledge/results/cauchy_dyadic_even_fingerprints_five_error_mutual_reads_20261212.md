# Even fingerprints correct five dyadic errors when all mutual reads are retained

**Marked cyclic-interval binary orientation digit.** With all base pairs, all base–extra pairs and all extra–extra pairs, **any bank with distinct even fingerprints has distance at least twelve**. In particular the same $\lceil\log_2 n\rceil+1$ legal fans that correct four errors on Mersenne orders $n=2^k-1$, $k\ge3$, also optimally correct five when we add their mutual comparisons. The same exact fan count holds for all odd $n\ge7$ with $\lceil\log_2 n\rceil$ odd, by [Hadamard's all-order parity construction](https://github.com/eliottcassidy2000/math/commit/a77617175d508c5c7dec9b060b46a3d203c5a0d0). For general odd $n\ge9$ this gives the same one-fan upper/lower gap as that construction, not a resolution of the even-logarithm ranges. The lower bound is the existing four-error bound, which already allows all mutual reads.

## Count all three blocks of the difference

Let $M$ be the old read difference, an even-degree graph, and let $W$ have the port fingerprints as rows. The added blocks are $MW$ and the upper triangle of $W^\mathsf T M W$. Each nonzero column of $MW$ has even weight. A degree-two old vertex sees the XOR of its two neighbors' fingerprints. Distinct even words have distance at least two, so such a row has weight at least two and implies cross-block weight at least four.

Write $b$ for the old weight. For $b\ge12$ no argument is needed. Otherwise:

- **Triangle** ($b=3$). Its cross weight is the sum of the three pairwise fingerprint distances. If that is greater than six, it is at least eight, and the new–new wedge is nonzero: subtracting one fingerprint from the other two gives two distinct nonzero binary vectors, which are independent. Thus total weight is at least $3+8+1=12$. If all three distances equal two, there are exactly three varying coordinates. The two difference vectors have supports of size two intersecting at one coordinate; their wedge has all three off-diagonal positions on those coordinates nonzero. Hence the exact weight there is $3+6+3=12$.
- **Four-cycle** ($b=4$). Its cross weight is twice the sum of the two opposite-pair distances, hence at least eight.
- **Five through eight old edges.** If every active vertex has degree two then the cross weight is at least $2b$. Otherwise there are $v\ge5$ active vertices and at least $2v-b$ degree-two vertices, since all other degrees are at least four. Their rows give at least $2(2v-b)$ cross bits. In both cases old plus cross is at least twelve.
- **Nine through eleven old edges.** A degree-two vertex gives at least four cross bits. Without such a vertex, the minimum degree is four, so $5\le v\le5$ and the only possibility is $K_5$ with ten edges. At most one of its cross rows is zero (each is the XOR of all five fingerprints plus that vertex's fingerprint), so its cross weight is at least eight.

All these counts concern actual realizable differences by the shared cycle-space construction, not arbitrary perturbations of a real matrix. Exact enumeration of all 32,767 seven-port differences gives minimum distance twelve, with 45 nearest nonzero differences.

## Sharpness when the even labels fill more than half the cube

In ambient dimension $L$, partition the even-weight words into cosets of the two-dimensional subspace spanned by $e_1+e_2$ and $e_2+e_3$. Each four-word coset has all mutual distances two. If more than half the even words are used, some coset supplies three distinct fingerprints. The corresponding legal triangle has distance exactly twelve by the triangle calculation. Thus for an $r+1$-fan even bank with $r=\lceil\log_2 n\rceil$, the bank's distance is exactly twelve. This includes the [Singer-order parity bank](https://github.com/eliottcassidy2000/math/commit/97ca4756a6c85d721f4732b0aa8a8d6c33949d41) and the above odd-logarithm ranges. It corrects five errors but not six, consistent with the separate [octahedral obstruction](https://github.com/eliottcassidy2000/math/commit/462ba9ac9b46065986b25eda0fd427805f1d10ee).

The gain over cross-only decoding is real: the parity bank's close triangle has cross-only distance nine, whereas its three mutual comparisons encode exactly the missing wedge. This uses the same legal fans but a different measurement bank.
