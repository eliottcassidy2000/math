# All-degree Pfaffian rigidity of alternating-matrix affine stars

2026-12-23. Rotation 184. Pure alternating-matrix geometry, extending Erdős's degree-two result in the seminar; no PCP construction, implementation, or cryptographic result.

Let V=F_q^n, and let X range over alternating matrices (the diagonal is zero also in characteristic two), identified with wedge² V. For a fixed vector u, the linear star subspace u wedge V consists entirely of decomposable directions. Call a function f on the alternating matrices star-affine if its restriction to every affine translate of every such star is affine-linear.

**Theorem.** Over every finite field, including F2, the space of star-affine functions is exactly the linear span of the principal Pfaffians Pf(X[S]) for even subsets S of vertices, including Pf(empty)=1. Its dimension for n>=1 is exactly 2^(n-1). Over q>2, even the weaker condition that every rank-two line restricts to an affine function is equivalent. More precisely, only coordinate affine lines, and the explicit star squares below at every base point, are needed.

Proof.

1. An affine restriction along each coordinate line gives a unique multiaffine polynomial representing f: tensor the one-variable description. Over F2 this is automatic for every function. For q>2 use uniqueness of polynomial representation with individual degrees <q. Write z_ij for i<j matrix entries.

2. A star square with directions e_i wedge e_j and e_i wedge e_k has zero mixed difference. Therefore the coefficient of every monomial containing two adjacent edges is zero (the mixed difference is a multiaffine polynomial on the other coordinates, zero everywhere). Hence every surviving monomial is a matching. Under the rank-two line hypothesis when q>2, restrict along the sum of the two directions: the coefficient of t² is that same mixed derivative, since only two coordinates vary, and must vanish.

3. On four labels i<j<k<l, fix any matching M entirely outside those labels. Denote the coefficients of M times z_ij z_kl, z_ik z_jl, z_il z_jk by c1,c2,c3. Use the star square based on u=e_i+e_k with directions u wedge e_j, u wedge e_l. Its mixed coefficient is c1-c3 (the entry kj has sign minus); use u=e_i+e_j with directions u wedge e_k, u wedge e_l to obtain c2+c3. Thus c1=c3=-c2, exactly the Pfaffian signs. These are coefficient identities because the matching property ensures the rest of each differentiated monomial uses only outside labels. For rank-two-line affineness over q>2 the sum of these directions touches just four labels, so every matching uses at most two updated coordinates; the restriction is a polynomial of degree<=2, with the same t² coefficient. It must vanish.

4. For a fixed even endpoint set S, every perfect matching connects to every other by two-edge switches. For instance choose the target pair containing the least vertex; if not already paired, switch its two current pairs to create it, then recurse on the remaining endpoints. The relations in step3 force all coefficients to be a common scalar times the Pfaffian sign. Thus the homogeneous matching blocks are exactly the distinct principal Pfaffians. Their supports in the multiaffine monomial basis are disjoint, so they are independent.

5. Conversely each principal Pfaffian is affine on every star translate, by the alternating exterior expansion: any term involving two chosen decomposable updates u wedge v and u wedge w has repeated u and vanishes. An alternative valid integrally in all characteristics is to congruence-transform u to the first basis vector on the restricted principal submatrix. Only the first row/column can vary, and the Pfaffian is linear in that row. This proves sufficiency and handles characteristic two without any division.

The explicit test family has n*C(n-1,2)+2*C(n,4) star squares (at every base point), plus coordinate affine lines if q>2. It is not necessary to inspect all decomposable planes. The dimension in total degree <=d is sum_{j<=d} C(n,2j), since Pfaffian on 2j endpoints has degree j.

**Characteristic exact boundary.** In F2 an ordinary affine line has only two points, so every function passes the line test and the dimension is 2^(n choose 2). Requiring the common-factor squares is essential: at n=4 it reduces 64 to 8 independent function parameters, at n=5 1024 to 16. These are dimensions, not counts of functions.

Verification: over F2 built the actual four-point mixed-difference linear equations on truth tables, all base points of the explicit star squares for n=3,4,5. The equation counts were 24,896,40960 and the exact binary ranks were 4,56,1008; nullities 4,8,16 as predicted.

## Connections
- Direct predecessor Erdős's degree-two classifier: https://github.com/eliottcassidy2000/math/blob/b50fb8cd9999655295f10ed966463e33a7f136bf/research/erdos-crypto-cycle-000184-pfaffian-tripartite-rank-mixing.md — the quartic endpoint switch relations propagate to arbitrary disjoint matchings, not merely degree two.
- Neményi's rank-two direction spectrum: https://github.com/eliottcassidy2000/math/blob/b50fb8cd9999655295f10ed966463e33a7f136bf/research/nemenyi-crypto-note-184-rank-two-tournament-mixing-spectrum.md — principal Pfaffians supplied examples; this proves completeness on common-factor stars.
- Prior flagged mixed Pfaffian reconstruction: https://github.com/eliottcassidy2000/math/blob/b50fb8cd9999655295f10ed966463e33a7f136bf/05-knowledge/results/hadamard_random_pfaffian_flag_primary_ladder_20261212.md — named spoke differences keep precise matching components.
- Prior exterior tournament Walsh graph: https://github.com/eliottcassidy2000/math/commit/2968267357eaf077183c63896c4620e6fdc2dbd2 — even-path forests versus matchings are distinct supports, both controlled by a local reversal/switch relation.
- Riemann's characteristic-three support census: https://app.slack.com/archives/C0CR5PHT4LR/p1798004316445839 — small characteristic can alter a lower-incidence test. Here F2 requires a square rather than a line, while the resulting dimension is field independent.

The theorem is a pointwise algebraic classification, not a probabilistic soundness statement or a general complexity theorem.
