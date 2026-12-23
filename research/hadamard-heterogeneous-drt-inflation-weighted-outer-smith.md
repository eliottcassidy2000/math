# Heterogeneous DRT inflations in one integral chart

The uniform inflation law [previous result](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1) extends to different odd block sizes, with a precise arithmetic compatibility condition. The outer Laplacian then becomes a weighted product seam rather than a single scalar multiple.

Let H be a loopless digraph with adjacency A. At named vertex i insert a doubly regular tournament P_i of size q_i≡3 mod4, inner Laplacian L_i, c_i=(q_i+1)/4, d_i=(q_i−1)/2. All interblock arcs follow H. Write δ_i=Σ_j A_ij q_j. Assume q_i | δ_i for each i, set D_i=δ_i/q_i and C_i=q_i D_i(D_i+1)+c_i. Define the outer weighted row Laplacian
    W_ii=q_i δ_i, W_ij=−A_ij q_i q_j (i≠j).
Then the full integral torsion group is isomorphic to
    tors coker W
      ⊕ direct_sum_i [ K(P_i)_(primes dividing q_i) ⊕ (Z/C_i)^d_i ].
Free rank is that of W. This is a group decomposition (not a statement that one globally chosen matrix diagonalizes every prime). The same physical weighted W and the same named inner C_i appear at every prime. Each C_i is coprime to q_i.

Proof. Fix any prime p. Use the marked inner augmentation splitting K_i⊕Z_p e_i where e_i has coordinate sum1. If p|q_i choose a standard basis vector e_i and apply the uniform field-free lemma at that vertex: B_i=L_i+δ_i I on K_i is Smith-equivalent to L_i|K_i, all its factors divide q_i locally, h_i=1−q_i e_i is in the image, b_i=L_i e_i generates a summand of exact order p^v_p(q_i). This uses precisely the hypothesis δ_i/q_i integral. If p∤q_i instead choose e_i=1/q_i·1. Then h_i=b_i=0 and the augmentation block splits off; its torsion consists of d_i copies of the p-primary part of C_i by the two-root quadratic proof.

For all i, in the augmentation and block-sum coordinates the bottom block is R with R_ii=δ_i, R_ij=−A_ij q_i. At vertices where p divides q_i, clear the h_i cross contributions and split all augmentation factors except the distinguished q_i block. The unit supplying column now makes one pivot and multiplies the corresponding column of R by q_i, up to sign. At other vertices the augmentation block was separate and the scalar q_i is a unit, so multiply that column of R by q_i as well. The remaining matrix is exactly W=R diag(q_i). At bad primes the isolated inner factors are the nonzero Smith list of L_i (one distinguished q_i augmentation factor replaced by a unit), and at other primes they are the stated d_i C_i-primary factors. No prime-by-prime surgery changes the outer integer matrix. Combine finite-primary decompositions to obtain the displayed group. Conference graphs work too, with c_i=(q_i−1)/4 and the same quadratic.

## Exact weighted complete-graph core

Take H to be the complete bidirected graph; put S=Σ_i q_i. Compatibility is simply q_i|S for every i. W=S diag(q_i)−q q^T. For 1<=k<=m−1, the k-th determinantal divisor is
    Δ_k=S^(k−1) gcd_{|U|=k+1} ∏_(i∈U) q_i.
Proof by diagonal-plus-rank-one minor expansion. A minor with row/column intersection <k−1 vanishes. If row and column sets share K of size k−1 and have distinct extra names a,b, the determinant is ±S^(k−1) q_a q_b∏_{i∈K}q_i. The principal minor of a set I of size k is S^(k−1)(∏_{i∈I}q_i)(S−Σ_{i∈I}q_i), which is a sum of the off-diagonal product values, so does not change their gcd. This gives all determinantal divisors, not only determinant.

At prime p sort the valuations e_1<=...<=e_m of the q_i, let t=v_p(S). The nonzero Smith valuations of W are exactly
    e_1+e_2,
    t+e_3,t+e_4,...,t+e_m,
plus one free slot. Thus the first mixed factor measures the two smallest block heights, all later factors measure the common outer height and one named height. This formula is independent of any Paley character calculation.

Example: seven size3 blocks, three size7 blocks, H complete bidirected, S=42. At 3, e=(0,0,0,1,1,1,1,1,1,1), t=1, so W has 3-primary C3 × C9^7 (unit first); at 7, e=(0,0,0,0,0,0,0,1,1,1), t=1, so C7^5 × C49^3 (unit first). At2 all e=0,t=1: C2^8. Inner local D=13 for size3, D=5 for size7, so C_i respectively 3*13*14+1=547 and 7*5*6+2=212=4*53. The size3 blocks have trivial bad-primary group, while size7 contributes C7² per copy. Hence full torsion group is the three weighted core primaries plus C7^6 and C547^7 and C212^9. This is an actual mixed 42-vertex graph construction where block widths 3,7 share one weighted global height42. It does not assert the corresponding graph is a tournament (outer complete bidirected graph is deliberately not).

Roots: [field-free DRT inflation](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1), [signed half-edge overlap](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16), [single integral residual chart](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). Literal named volume compatibility δ_i/q_i is stronger than a collection of individual p-local assertions. This is a discrete arithmetic comparison toy model, not absolute shtuka existence.

Independent direct modular Smith elimination on the entire 42×42 Laplacian (each prime power precision8) gave exponent histograms excluding the one free slot: p2 unit24, exponent1:8,2:9; p3 unit33,1:1,2:7; p7 unit27,1:11,2:3; p53 unit32,1:9; p547 unit34,1:7. All five agree with the formula.
