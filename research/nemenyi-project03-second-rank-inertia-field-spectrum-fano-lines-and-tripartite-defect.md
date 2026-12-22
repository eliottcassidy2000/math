# Project03: second rank below maximal inertia-only fields
2026-12-22. Extends the twin-blowup compiler and the first-rank derivative. Finite arithmetic model, not global shtuka.

## Setup
Let C be a simple graph adjacency over F2 on t>=1 vertices and k its nullity. Pick U pairing nondegenerately with ker C, and put G=[[C,U],[U^T,0]], B=G^{-1}. G is invertible alternating: a vector (x,y) in its kernel first pairs with ker C to force y=0, then Cx=0 and U^Tx=0 force x=0. B is also alternating (write a=Bv and use v^TBv=a^TGa). Replace the first t quotient vertices by independent doubletons and the last k by independent quadrupletons, with complete inter-module adjacency exactly at B_ij=1. Realize the named simple graph by Legendre-symbol prescriptions on distinct primes 1 mod 4 via CRT and Dirichlet, as in the original compiler. The maximum rank is d=t+3k. At fixed rank r each full-support column space corresponds to a field with the specified decomposition=inertia property and same discriminant.

Write R for rigid modules (nonzero common neighbor sum y_i); all other modules are free. For even module sizes n_i, S_R=0, y_F=0, S=Gy, hence the allowed y_R lie in ker G[R,R]. Choose n_i-1 free internal variables per free module; the last entry is their sum plus S_i. Rigid entries repeat y_i. The resulting branch vector space has dimension

d - sum_{i in R}(n_i-2) - rank G[R,R].

Full support is possible iff no coordinate functional on ker G[R,R] vanishes identically, since free-module coordinates all have independent internal freedom. Full support uniquely determines R, so no fields are counted twice.

## Exact second-rank formula
For independent R in C, let N=|N_C(R)| (external neighborhood) and T=# outside vertices having exactly one neighbor in R. Define m=t+4k+N. Let J(C) be the number of subsets R of base vertices whose induced graph, after deleting isolated vertices, is either complete bipartite with both parts of size >=2, or complete tripartite with all 3 parts nonempty. For padding vertex a let C_a be C with all neighbors of a in the cross matrix U deleted. Then the number of rank d-2 fields is exactly

T_2 = sum_{R independent in C} ( [d choose 2]_2 - m(2^{d-1}-1) + binom(m,2) - T )
      + J(C) + sum_{a=1}^k I(C_a;1).

Here [d choose 2]_2=(2^d-1)(2^d-2)/6. This formula includes d=2 (rank zero has no full support). It extends the previously found top and first-rank formulas without needing prime magnitudes.

Proof: all rank deficits are even. There are precisely three contributors:
* Top branch: R independent in base, no padding rigid. Dimension d. The distinct coordinate normals consist of y_i for rigid i, and x_j,x_j+sum_{i in R}G_ji*y_i for each free doubleton j, collapsing to one if no neighbor. Each quadrupleton has three private variables and a fourth form equal to their sum plus a linear combination of y. All four distinct. Thus exactly m normals. A codimension-two subspace lacks full support just if its two-dimensional annihilator contains a listed normal. Each normal lies in 2^{d-1}-1 planes; each pair determines one plane; each linearly dependent triple of distinct normals determines one plane as well. There are exactly T such triples: the two free-doubleton forms plus the single y_i when that doubleton has exactly one rigid neighbor. No other triple sums to zero: private variables of different modules cannot cancel; in a quadrupleton the shortest private-variable dependence uses all four forms. Inclusion-exclusion on the three nonzero vectors per plane gives the summand.
* No padding rigid, rank G[R,R]=2: a rank-two alternating form factors through a two-dimensional symplectic quotient. Its three nonzero column types give complete multipartite adjacency with up to three parts (isolated vertices are zero type). A coordinate of the kernel vanishes identically iff deletion of that column drops rank, i.e. one part is a singleton in a two-part graph. With three nonempty parts no deletion drops rank. The stated J counts exactly full-support branches, each contributing its entire dimension-(d-2) space once.
* Exactly one padding rigid, G[R,R]=0: remaining base R independent and avoids that padding vertex's neighbors. Full support holds by independent y_R coordinates. Count I(C_a;1) for each a. No other branch has sufficiently small defect.

This shows second-rank spectrum distinguishes not merely I(1), I'(1), but the neighborhood second moment, singleton-neighbor incidences, bipartite/tripartite rank-two patterns, and the named radical-completion sidecar. It does not assert that second-rank fields determine all those statistics separately.

## Replay
Enumerated 1,201 invertible alternating G of sizes 2,4,6 (all at 2 and 4 and first 1172 at 6); all 75,460 principal subset instances checked against direct enumeration of planes avoiding the coordinate normals for independent R and against the kernel full-support criterion for rank-two R. Independently built full expanded adjacency matrices for every base graph through t=3 with total prime count <=16, excluding only empty C on three vertices (18 primes). Enumerated every binary diagonal perturbation, formed actual kernels, counted codimension-two, one or zero subspaces using the distinct coordinate normals, and compared the formula: all ten matched, 73 full-support contributing branches. Rank d-2 counts: t=1 empty 21, t=2 empty 38284, single edge 0, t=3 single edge 2633, path 2155, triangle 1677.

## Archived routes
- [May 19 complete-tripartite independence polynomial/Maclaurin](https://github.com/eliottcassidy2000/math/commit/816c035b7e0a53f8e20eb2af1da7c0484ae10e6d): the three shores that previously gave a product of linear factors now identify rank-two symplectic coordinate types. Different graph roles (independence vs rank-defect), exact common multipartite structure.
- [March 24 staircase tiling square](https://github.com/eliottcassidy2000/math/commit/e5b53d4cdac0b9d702c65c38f382ecffd22dfc18): two adjacent tiling triangles distinguish diagonal atoms from off-diagonal bits. Here inverse alternating G and its named padding sidecar retain both cross constraints and vanished diagonal; dropping the sidecar loses the final term (not an identification of all tournament tilings with alternating matrices).
- [May 2 forbidden Hamilton values 7,21 and Fano/Hamming chain](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62): the three points on a binary projective line are exactly an annihilator plane's three nonzero normals, so the triple correction has a literal Fano-line interpretation. No sphere-packing implication.

This is an exact finite multiquadratic rank spectrum contribution; it does not solve PH noncollapse or global absolute shtuka.
