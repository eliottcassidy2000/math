# 058: Complete clique-defect subcase of maximum-diamond conjecture

Scope: [000058-minrank-to-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000058-minrank-to-lpn) is cryptographic; manifest only inspected. Independent tournament spectral result for [Belkouche et al., Conjecture 17](https://arxiv.org/abs/1906.04672), continuing [055](https://github.com/eliottcassidy2000/math/commit/32cf2cd1417a40dcaa513fc7742802e725ccdf2c).

Let n=4t+1≥5. In the canonical equal-degree-parity gauge write G=A^TA=(n−2)I+J−4H. Suppose H is the ordinary adjacency matrix of a disjoint union of cliques (including singleton components). Then H MUST consist of exactly four components of sizes t,t,t,t+1. Thus the conjectured maximum diamond count is attained exactly on this defect family. No other clique-size partition can even satisfy the required skew Gram spectrum. This is a classification, not merely construction 048.

## Proof
Write component sizes h_1,...,h_k, N=n+2=4t+3. Then
G=N I+J−4⊕_i J_{h_i}.
On the orthogonal complements of each component-constant vector, G acts by N with total multiplicity n−k. On the orthonormal component-constant frame it is D+vv^T, with D=diag(d_i), d_i=N−4h_i, v_i=√h_i. No d_i is zero because N≡3 mod4. An actual odd-order skew orientation has rank n−1: any principal even-order submatrix has odd nonzero Pfaffian. Thus G has a simple zero and every positive eigenvalue has even multiplicity.

Group repeated d_i into r distinct values. Within a repeated group only one direction couples to v: the other directions retain the eigenvalue d_i. In the r-dimensional active space the rank-one update has r simple secular eigenvalues, strictly interlacing the distinct poles d_i (because each active squared coordinate is positive), with one root beyond the last pole. In particular none coincides with any d_i. To occur in G with even multiplicity when positive, each secular root must therefore coincide with N, the only eigenvalue from the other invariant frame; since secular roots themselves are simple, at most one can do so. The only other permissible secular root is the unique zero. Hence r≤2.

All d_i equal is impossible: if k≥2, semidefiniteness forces d_i>0 (none zero), leaving no zero; if k=1 then G's component-constant eigenvalue N−3n<0. Thus r=2. The two secular roots are 0 and N, and the positive root N satisfies
1=Σ h_i/(N−d_i)=k/4.
Consequently k=4. At most one d_i can be negative, because at least two negative diagonal directions cannot be repaired by a rank-one positive update (restrict to v⊥). At least one must be negative to create zero. Therefore there is a single large component L with d_L<0, and exactly three components of the same smaller size h. Singularity gives
1=−Σ h_i/d_i, or Σ 1/d_i=0 since k=4.
Thus d_h+3d_L=0. This is N=3L+h; combine with n=L+3h=N−2 to obtain L=h+1, h=t. Done.

The energy e(H) is three C(t,2)+C(t+1,2)=2t²−t, exactly the published conjectured threshold. This applies to any realized tournament with such a Gram defect, independently of its parent construction. It does not claim that every matrix with these component sizes is realizable.

## Structural consequence for next counterexample search
An improvement at n17 (remaining K∈{702,704,706} after 056) must have a weighted defect or a simple support containing an induced nonclique component (an induced P3). In particular every ordinary four-clique Ferrers candidate is classified and cannot improve. The proof uses the precise eigenvalue multiplicity constraint overlooked by counting only rational resolvents; it supplies a pruning rule for the component DP.

## Dictionary
This is the literal three-equal/one-extra tetrahedral split of the user's 3→5 symmetry motif, forced by an interlacing spectral-rank argument. It meets old Ferrers disjoint staircase blocks, rooted metagraph tilings, and S-unit same-frame compatibility. The peer's paired Walsh and Moore induced-component witnesses are related named incidence models. The general maximum-diamond conjecture and finite order17 case remain open here.
