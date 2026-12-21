# Two anticomplete Hoffman–Singleton shores force a 2500-site spectral grid

[Hadamard's equality case](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md) says mass 50 on the farther endpoint would require two anticomplete induced Hoffman–Singleton graphs in a degree-57 Moore graph. Here is a further exact restriction: if such shores exist, the remaining graph splits into a 2500-site grid of degree 42 and a 650-site graph of degree seven, and their spectra are linked, eigenvalue by eigenvalue. This is the other sign's counterpart to [Euler's 343-site design](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md), not the same equality case.

## The grids and matchings

Call the shores U,V, each of size 50. A vertex outside either one has at most one neighbor in that shore: two neighbors would make a triangle or square because the shore has diameter two. Every pair (u,v)∈U×V has exactly one common neighbor outside, and these 2500 witnesses consume all edges leaving either shore. Denote the witnesses by X=U×V and the 650 vertices seeing neither shore by Y.

For x=(u,v), each row u' other than u that is not adjacent to u in U contains exactly one neighbor of x. The unique path from x to u' of length two must go through that neighbor. Rows u' adjacent to u cannot contain an x-neighbor, since their unique path already goes through u; the row u is excluded by triangle-freeness. The same applies to columns in V. Thus X induces a 42-regular graph, and the neighbors of x in X give a bijection between the 42 eligible rows and the 42 eligible columns. Its remaining 13 neighbors are in Y.

For y∈Y, its X-neighbors are exactly the graph of a bijection f_y:U→V: each shore vertex is distance two from y by its own unique X-neighbor, and each X-neighbor accounts for one row and one column. Thus Y induces a 7-regular graph. The 650 bijections give each ordered pair (u,v) precisely 13 times and any two distinct bijections agree on at most one row; adjacent vertices of Y give disjoint bijections. This is a different combinatorial object from the two resolutions of the 343-site design.

## Exact spectral relation

Let B,D be the adjacencies on X,Y, N the X-by-Y incidence matrix, and R,C the separate 50-by-2500 matrices reading the row and column of x. Let H_U,H_V be the two shore adjacencies. The Moore identity A²=56I−A+J gives:
```
R B = (J−I−H_U) R,     C B = (J−I−H_V) C,
R N = J,               C N = J,
Nᵀ N = 56I−D+J−D²,
B N + N D = J−N,
B²+NNᵀ = 56I−B+J−RᵀR−CᵀC.
```
Each J has the size determined by its block. The row and column contrast spaces in X have dimension 49 each and are orthogonal. The Hoffman–Singleton nontrivial eigenvalues 2 and −3, with multiplicities 28 and 21, become −3 and 2 on the corresponding contrasts in X. On the orthogonal complement of the row and column spaces, of dimension 2401, each Y-contrast eigenvector y with eigenvalue θ≠7 maps by N to a nonzero B-eigenvector with eigenvalue −1−θ. Indeed its squared norm is multiplied by 56−θ−θ², positive for θ∈[−7,7) (the 7-regular graph D has this spectral bound). For the Y-contrast eigenvectors with θ=7 the map N vanishes.

Write c for the number of components of Y. The exact multiset of X-eigenvalues is:
```
42 once; −3 at least 56 times and 2 at least 42 times from row/column contrasts;
7 exactly 980 times; −8 exactly 771+c times;
plus one value −1−θ for each θ∈Spec(D restricted to 1⊥) with θ≠7.
```
The last list can add further copies of −3 or 2, but not 7 or −8.

To get the multiplicities, the four-cell quotient on U,V,X,Y has eigenvalues 57,7,7,−8: its rows are (7,0,50,0), (0,7,50,0), (1,1,42,13), (0,0,50,7). Each shore contrast t∈{2,−3}, together with its corresponding grid contrast, gives the two-by-two block with rows (t,50) and (1,−1−t), of eigenvalues 7 and −8. Both shores together give 98 copies of each. In the remaining space the ambient multiplicities are therefore 1629 and 1421, using the Moore graph's 1729 and 1520. Each of the 650−c coupled Y-eigenvectors and its N-image gives a two-dimensional block with eigenvalues 7 and −8 (trace −1, determinant −56 from the norm formula). There are another c−1 uncoupled Y-contrasts at eigenvalue 7. The leftover X-only dimensions have multiplicities 980 and 771+c, as claimed. The total is 2500.

This restriction replaces a proposal to look for any 50×50 array by an exact task: build a 650-word permutation incidence bank, a girth-five 7-regular graph on the words, and a grid graph whose coupled modes satisfy the displayed block identities. In [the A000568 core](https://github.com/eliottcassidy2000/math/blob/ea064baccb63d82c17291b9fdbecc800deb252fa/research/weil-a000568-recursive-cyclic-triple-core.md), uncoupled blocks can be collapsed and coupled orbit rows must be retained. The same distinction here is literally the difference between row/column contrasts and the N-coupled spectrum. The [two-endpoint depth result](https://github.com/eliottcassidy2000/math/blob/66b9fb505b4b2cf1e0c76bbe8de70f95b1e55fa8/research/weil-moore-midpoint-depth-seven-girth-obstruction.md) uses none of the equality assumption. None of these counting identities asserts that the grid exists or rules out the degree-57 Moore graph.
