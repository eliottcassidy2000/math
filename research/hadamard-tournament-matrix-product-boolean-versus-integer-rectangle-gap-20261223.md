# A literal tournament triangle product and exact Boolean/integer rectangle gap

Circular pass 64, directory 000003. Cryptographic implementation methods excluded; standalone matrix/tournament geometry.

Given binary A (a×m) and B (m×b), form a tournament on three labelled shores X,Y,Z of sizes a,m,b. Direct x_i→y_j iff A_ij=1, y_j→z_k iff B_jk=1, and z_k→x_i for every opposite pair; internal arcs arbitrary. Then the number of directed triangles through the named edge z_k→x_i with middle vertex in Y is exactly (AB)_ik over the integers. Reversing the opposite edge instead reads (# zeros in both legs)=m-row_i(A)-col_k(B)+(AB)_ik. Flipping either leg reads the other two cells of the local joint 2×2 table. The product count plus the two marginals is thus an exact sufficient register for every choice of sign at the seam.

Each middle vertex j contributes the indicator rectangle R_j×C_j with R_j={i:A_ij=1}, C_j={k:B_jk=1}. Thus:
- realizing a nonnegative integer target matrix by these triangle counts is precisely a multiset exact rectangle sum;
- if the target is Boolean, arithmetic product forces rectangles to be disjoint in their occupied cells;
- realizing only the existence of a triangle is Boolean OR-product and allows rectangles to overlap.

**Sharp gap for the off-diagonal matrix J_n-I_n.** Arithmetic representation needs exactly n middle vertices for n>=2. Its real rank is n (eigenvalues n-1,-1,...,-1), giving the lower bound on the inner dimension; one singleton-row rectangle per vertex attains. In contrast the minimum middle size for its Boolean representation is the least r with binom(r,floor(r/2))>=n.

Proof: any all-one rectangle R_i×C_i avoids the diagonal, so R_i and C_i are disjoint. Enlarge C_i to the complement of R_i; the product remains supported off-diagonal. Give each named vertex v its signature S_v={i:v∈R_i}⊆[r]. To cover every ordered pair v≠w requires S_v not contained in S_w, hence the n signatures form an antichain. Counting longest chains in the subset lattice gives ∑_v 1/binom(r,|S_v|)<=1: a uniformly permuted maximal chain contains each S_v with that probability, and at most one antichain member. Therefore n<=binom(r,floor(r/2)). Conversely choose n different subsets of one middle layer and take those membership rectangles. They cover every distinct ordered pair and no diagonal. QED.

Examples:
```
n   integer-middle    Boolean-middle
5          5                4
7          7                5
21        21                7
27        27                7
64        64                8
125      125                9
```
The 125 is exactly one below binom(9,4)=126; 64 fits into 70 signatures on eight names; 27 fits into 35 on seven. This is a real graph/matrix information-constraint gap, not an equation equating those numbers to existing metagraph counts. Boolean reachability can compress a whole opposite-shore interface into a logarithmic number of middle vertices, but integer triangle counts need all n in this example. The hypothetical tournament matrix dictionary must say which semiring it is using.

Archive: checkerboard additive CRT rectangle (mark actual opposite cell), companion fiber linearizes Boolean join (disjoint OR is integer product), capped prime-deletion marked slide (same endpoint labels matter). This is a concrete version of the user's two triangular tiling/matrix theme. No field multiplication implementation or cryptographic primitive analysis was used.
