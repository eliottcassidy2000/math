# Exact higher even derivative pass law for the symmetric binary carries

Inspired by [note 210 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000210-gowers-u4-polynomial-inverse), in particular its fourth-derivative test. This is a direct norm evaluation for a specific family, not an inverse theorem.

For n binary variables write E_{2k}(x)=Σ_{|I|=2k}∏_{i∈I}x_i over F₂. At k a power of two this is the corresponding binary weight digit because Lucas's theorem gives binom(wt,2k) mod 2. Put m=floor(n/2). The exact chance that the 2k-th additive derivative in independent uniform directions is ONE, for 1≤k≤m, is

P_{m,k} = ∏_{i=1}^k(1−2^(−(2i−1))) ∏_{j=0}^{k−1}(1−2^(−2(m−j))).

For k>m it is zero. Thus for k=2 the fourth derivative test on E₄ passes with probability
1−(7/16)(1−2^(−2m))(1−2^(−2m+2)),
and ||(-1)^E₄||_{U⁴}^16 equals
1−(7/8)(1−2^(−2m))(1−2^(−2m+2)) → 1/8.
Despite increasingly many named variables the fourth derivative has limiting zero probability 9/16 rather than 1/2. No assertion about correlation with a particular cubic is needed.

Proof. The polar form B of E₂ has matrix I+J, alternating with rank 2m (its radical is zero when n even, span of all-ones when odd). The 2k-fold additive derivative of E_{2k} is independent of basepoint and equals the alternating determinant sum over all 2k distinct physical columns. On the other hand the Pfaffian of the 2k×2k matrix B(v_i,v_j) is an alternating multilinear form (expand over pairings; terms cancel when any two input vectors agree). At every list of distinct coordinate basis vectors it takes value (2k−1)!! mod2=1, the same as the derivative. Hence these two multilinear forms coincide. The Pfaffian is 1 precisely when the restricted Gram matrix is nonsingular.

Pass to the symplectic quotient of dimension 2m; projected directions are independent uniform. The desired ordered 2k-tuples span a nondegenerate 2k-subspace and are a basis thereof. Count symplectic bases of those subspaces by repeatedly selecting a nonzero vector and a partner pairing to 1 inside the current orthogonal complement. This gives ∏_{j=0}^{k−1}(2^(2m−2j)−1)2^(2m−2j−1) ordered paired bases. Every subspace has exactly |Sp(2k,2)| such bases; replace them by all |GL(2k,2)| bases, and divide by 2^(4mk). Using |GL|/|Sp|=2^(k(k−1))∏_{i=1}^k(2^(2i−1)−1) reduces the probability to the claimed formula.

Verification: exhausted every direction tuple at n=2,3,4,5 for k=2, totaling 1,118,464 derivative/Pfaffian comparisons. Ones counts 0,0,20160,322560, respectively, matching the formula exactly.

Connections:
- [Symmetric mod-four triangle phase](https://github.com/eliottcassidy2000/math/commit/66cedfb78a4c29a4061a49a7a2f932bcee8ac6a4) handles the previous weight digit, while the divided Pfaffian provides all higher even derivatives.
- [Six-dimensional constant-contraction-rank 3-form](https://github.com/eliottcassidy2000/math/commit/05f4a4d2fe2453d97a5502136b81549104189f4c) isolates a different exterior form with intrinsic local rank.
- [All-depth Boolean moment null supports](https://github.com/eliottcassidy2000/math/commit/6b119b2a6b43224c728b10338f1cd845b0d7a53f) read affine flats via named hyperedges, contrasting this nondegenerate subspace count.
- [Hardy's eight-mask third-bit reflection](https://github.com/eliottcassidy2000/math/commit/a48956645481ee1495f1f66c7c5c8ed4006bd2f5) keeps the same E₄ digit physically marked; its covering condition is distinct from the random directional derivative test.
