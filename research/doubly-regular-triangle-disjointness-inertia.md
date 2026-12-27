# Exact inertia at −1 for doubly regular triangle disjointness graphs

**Proved.** Let T be a doubly regular tournament of order n≥11, let b be its number of directed triangles, and let E be the b-by-binomial(n,2) directed-triangle/arc incidence matrix. Let r be the real rank of E. The triangle disjointness adjacency D has exactly n−1 eigenvalues below −1, b−r at −1, and r−n+1 above −1. Moreover the n−1 low eigenvalues are all at most −1−(n+1)(n−9)/8. No assumption about circulant presentation or group action is used.

This complements the [all-order non-SRG test](https://github.com/eliottcassidy2000/each-problem/commit/909c8bc5dc98361caff82f4ae042ac7d8185717e), which compares common-neighbor counts rather than spectral inertia.

## Proof

Let V be the triangle/vertex incidence matrix, and B the arc/endpoint incidence matrix (two ones per row). Then EB=2V. Every triangle has three arcs, so E1=3·1. Entrywise inclusion-exclusion for two triangle supports gives

    K := D+I = J − VVᵀ + EEᵀ.

This is the signed version of the [weighted incidence trace split](https://github.com/eliottcassidy2000/each-problem/commit/259fa65f15f08992d30a27360fff4ffeb4d75977). In particular K is zero on ker Eᵀ. Work on W=im E, which contains 1 and im V.

Every arc of T lies in λ=(n+1)/4 directed triangles. Every vertex lies in v=(n−1)λ/2. Thus VᵀV=(v−λ)I+λJ, and EEᵀ has row sum 3λ and operator norm 3λ (it is positive semidefinite with nonnegative entries). The subspace U=V(1⊥) has dimension n−1 and lies in 1⊥. For x in U,
    
    xᵀKx ≤ (3λ−(v−λ))||x||² = −λ(n−9)||x||²/2.

This gives the quantitative eigenvalue bound by min–max. On W∩(im V)⊥ the form is strictly positive: the negative term vanishes and Eᵀ is injective on W. The vector 1 is an eigenvector of K with eigenvalue deg(D)+1>0 since disjointness is regular (the number of triangles disjoint from a named triangle is b−3v+3λ−1). It is orthogonal to W∩(im V)⊥. Thus we have a positive subspace of dimension (r−n)+1, a negative subspace of dimension n−1, and the exhibited kernel dimension b−r. Their dimensions account for the entire space, proving exactness.

A smaller characteristic-polynomial computation is also available: K=E L Eᵀ where L=I−BBᵀ/4+J/9 on arc space. Sylvester's determinant identity shows that K and L EᵀE have the same nonzero spectrum with multiplicities. The inertia conclusion is for the symmetric triangle graph matrix, not a claim of symmetry of the compressed product.

## Checks and limits

The rational rank r cannot exceed binomial(n−1,2): each row is a directed circulation with the arcs oriented by the tournament. Modular elimination over F_1009 achieves this upper bound on the prime Paley examples below, which also verifies the rational rank there. The Gram entry identity was checked on the entire ordered triangle-pair array of all four examples (340,482 entries).

| Paley order | Directed triangles | Arc-incidence rank mod 1009 | Inertia of D+I (positive, negative, zero) |
| --- | ---: | ---: | ---: |
| 7 | 14 | 13 | (7,0,7), since D is seven disjoint edges |
| 11 | 55 | 45 | (35,10,10) |
| 19 | 285 | 153 | (135,18,132) |
| 23 | 506 | 231 | (209,22,275) |

To replay the rank checks, construct arcs i→j when (j−i) mod n is a nonzero square, put one row `1_{e in C}` per cyclic triple C, and eliminate left-to-right over F_1009. No claim is made here that this prime-field rank holds for every doubly regular tournament, or that their full disjointness spectra coincide. Order 7 is a genuine hostile case for the strictly-negative-count assertion.

## Archive connections

- [Residual hinge Gram law](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/01-canon/theorems/THM-2216-residual-capacity-hinge-gram-law.md): keep the positive incidence Gram before applying any scalar bound.
- [Physical cyclic Gram kernels](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/session197/path-polynomials/GRAM_FOREST_README.md): use strict positivity on the visible quotient, not on its entire carrier.
- [Quadratic signature refutation](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/01-canon/theorems/THM-300-quadratic-signature.md): a similar negative-count pattern for a different matrix was only finite evidence. Here the dimensions are forced by explicit subspaces.
