# A binary edge-grid form controls two odd-prime ranks

This uses the [edge-grid Smith and discriminant result](https://github.com/eliottcassidy2000/math/blob/6eb957ddcd61165b6bedd89167f8ede1f202c907/research/weil-moore-57-edge-grid-exact-smith-and-transversal-lattice.md), the [marked rectangle pairing](https://github.com/eliottcassidy2000/math/blob/7c48bd8f4fa659cd0bff8ee3ef19a3af75861f15/research/moore57-edge-grid-discriminant-pairing-plaquette-recovery.md), and the [tripled Petersen form](https://github.com/eliottcassidy2000/math/blob/026e603d412ddb095228ace8a8dad2bde47ae7e2/research/petersen-cut-glue-ternary-witt-and-quinary-twist.md). Everything below is conditional on the existence of the degree-57 graph.

Let A be its full adjacency, H an edge-rooted grid adjacency, and W the integral zero-row/column lattice. For p=3,5 define g_p=rank over F_p of H+8 on W/pW. Let E_- be the saturated integral (−8)-eigenlattice inside W, of rank 1408. Its 2-local form is even unimodular. Denote by a the Arf invariant of x↦(x·x)/2 mod 2 there, 0 for the hyperbolic type.

**Cross-prime constraints:**
```
rank_Fp(A+8I) = 113 + g_p     for p=3,5;
g_3 is even;
g_5 ≡ a (mod 2).
```
Thus the full ternary rank is odd, and the parity of the full quinary rank is 1+a. In particular the binary form type a is the same at every marked edge, because the full quinary rank is independent of the edge. At 5, A+8I is the negative of the graph Laplacian. The statement at 3 is about the shifted adjacency, not that Laplacian.

## Determinant of the integral eigenspace

The bilinear form on W is the ambient grid dot product, with Gram determinant 56^110. Away from 3 and 5 the integral eigenspace projections exist, with denominators dividing 15. The earlier edge-grid calculation identifies the primary discriminants: E_- is unimodular at 2 and carries the entire W discriminant at 7, of order 7^110. At all primes outside {2,3,5,7}, both eigenspaces are unimodular.

At p=3,5 the lattice W is unimodular. Projecting W to the rational (−8)-space gives E_-^*: this follows by extending any integral linear functional from the primitive E_- to W, then using unimodularity. The projector is (7I−H)/15. Its numerator has image 15E_-^*, contained in E_-. Mod p the numerator is −(H+8I). Since E_- is primitive, its reduction injects into W/pW. Therefore the rank g_p is exactly the dimension of 15E_-^*/pE_-; equivalently it is the dimension of E_-^*/E_- at that prime. The group is elementary because it is killed by 15. This yields the exact positive determinant
```
det E_- = 7^110 · 3^g_3 · 5^g_5.
```

Every x∈W has even norm: its entry sum is zero and x_i²≡x_i mod 2. Over Z₂ the restriction to E_- is unimodular by the discriminant result. An even unimodular 2-adic lattice of rank 2r splits into binary unimodular planes: the reduction of its Gram form is alternating and a unit off-diagonal produces such a plane, which can be split off. In a plane with Gram [[2u,b],[b,2v]], b odd, the determinant is 4uv−b²≡−1+4uv mod 8 and the quadratic Arf contribution is uv mod 2. Multiplying these congruences gives determinant (−1)^r 5^a mod 8. Here r=704 is even and 7^110=1 mod 8. So 3^g_3·5^g_5≡5^a mod 8; the residues 3 and 7 are impossible, proving g_3 even and g_5≡a.

One can compute that Arf invariant without constructing integer eigenvectors. Over F₂ reduce W using the zero row/column equations and restrict the induced quadratic form x↦(x·x)/2 to im(H+I)|W. This is legitimate on W/2W because W is even, and im(H+I) is precisely the (−8)-summand there: its two eigenvalues are 8 and −7. The latter is 1 mod 2. A symplectic basis then evaluates the Arf invariant.

## Recovering the full ranks from the grid ranks

For p=3,5 the row count q=56 is a unit, giving a direct full-vertex decomposition: W; two 110-dimensional sectors for the sum-zero parent and grid-row (or grid-column) pairs; the five constants on (first endpoint, second endpoint, first-side parents, second-side parents, grid). In each sum-zero side the adjacency pairs a parent contrast with its constant-on-row transfer, with A+8 represented by
```
[[8,q],[1,7]].
```
It has rank one over each F_p, for 55 independent contrasts on each side. In the five-cell quotient the A+8 matrix is
```
[8,1,56,0,0]
[1,8,0,56,0]
[1,0,8,0,56]
[0,1,0,8,56]
[0,0,1,1,63].
```
Direct elimination gives rank three at both primes. This proves the additive constant 110+3=113.

A small extra check: g_p≥55 at either prime, and g_3≥56 by parity. Put w and −w on two rows, with w total zero. The exterior image of H+8 equals that of H there. The [two-row difference pencil](https://github.com/eliottcassidy2000/math/blob/aeda1ee58722e7bb875c594968696687903298f9/research/moore57-edge-grid-two-row-contrast-distance.md) reads every difference along the complete directed graph of columns except the diagonal and one direct matching. This graph is connected, so zero exterior image forces w constant. Since 56 is a unit here, total zero forces w=0.

These tests tie different residue characteristics through an actual integral lattice. They exclude candidates violating the rank parity or the edge-to-edge form invariant. No such violation is proved for a general graph, and the degree-57 existence question is still open.
