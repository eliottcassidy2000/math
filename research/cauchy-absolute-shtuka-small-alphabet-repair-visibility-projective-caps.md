# Small-alphabet repair visibility: sharp pair charts and binary triple charts

The [large-alphabet construction](https://github.com/eliottcassidy2000/math/blob/55517d5f1f0faa2e3b2a65e06da7d5fc0baea843/research/absolute-shtuka-multigrade-chart-visibility-sharp-repair-range.md) uses polynomial evaluations when the alphabet has at least as many elements as grades. With a small scalar alphabet, the minimum shrink index is set instead by how many projective points can support independent column tests. Keep the same coupling model: a submodule of an m-coordinate alphabet, no nonzero word on a single coordinate, and every named r-coordinate projection full and uniform under the uniform coupling law. Shrink and enlarge indices are |C| and |alphabet|^m/|C|.

## Sharp scalar field cases

For pair charts over F_q (m>=3), the smallest possible dimension is
```
k_2 = min {k : (q^k−1)/(q−1) >= m}.
```
For triple charts over F_2 (m>=4), it is
```
k_3 = 1+ceil(log_2 m).
```
In each case every integer dimension k from the stated minimum through m−1 occurs, with identical recorded charts.

**Pair proof.** The generator columns must be nonzero and represent distinct projective points. For any allowed k, begin with the k basis columns and an all-ones column. These form a full-support circuit, so deleting any one still leaves a spanning set; add arbitrary unused projective points to get m columns. Full rank after any single deletion is precisely the no-single-coordinate-word condition. The same single-coordinate condition bounds dimension by m−1.

**Binary triple proof.** If S is the set of nonzero generator columns, any three must be linearly independent. For any a in S the translates S and S+a are disjoint, or else there is a dependent triple. Thus |S|<=2^(k−1). The affine hyperplane of odd-weight columns attains the cardinality constraint. For spanning and single-deletion rank, begin with the k basis vectors. If k is odd, add their sum, an odd-weight full-support circuit. If k is even and m>=k+2, add two sums omitting different basis vectors; both have odd weight, and their circuits together cover every basis vector. Then add arbitrary unused odd-weight vectors. In the remaining case k even and m=k+1, take the basis and the sum of all basis vectors without requiring affine-hyperplane membership. Their only nonzero relation has weight k+1>=5, so every triple is still independent. This accounts for all k.

## Prime-power thickness over Z/p^a

For pair charts put q=p above; for the binary triple case put p=2. The exact minimum |C| is p^(a k_r), and every free rank k_r,...,m−1 still occurs over Z/p^a with the same uniform full charts. No assertion is made here about every intermediate *nonfree* module order.

For the lower bound, reduction of C mod p gives a linear code of dimension at least k_r by the projective argument; its independent lifts have a unit minor and therefore freely generate a submodule of order at least p^(a k_r). Conversely lift the displayed generator matrix entrywise. Each required projection and each single deletion has a unit minor, so the lift is free, all charts are full, and no singleton-supported word exists even at higher digits. This is a unit-minor argument, not an identification of the ring with a finite field of the same size.

The same integral named transports can be used for all these lifts: in each grade use U=[[1+p^(2a),p^a],[p^a,1]], with identity on the other grades. It acts trivially on the residue alphabet and its characteristic polynomial distinguishes the rational grade from the identity action, as in the large-alphabet construction. For six binary grades the minimum shrink index jumps from 8 with all pair charts to 16 with all triple charts; with alphabet Z/2^a these become 2^(3a) and 2^(4a). This is an elementary integral-lattice visibility test, not an arithmetic Frobenius construction.
