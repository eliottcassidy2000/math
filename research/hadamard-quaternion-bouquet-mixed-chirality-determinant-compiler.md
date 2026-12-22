# One quaternionic determinant implements an arbitrary mixed chirality row
2026-12-22. Physical compiler for the mixed signed-volume oracle in Riemann, Neményi and Shannon's 1,4,7,8,8,8,15 fixed bank. This is a **new augmented network**, not an ordinary scalar-mass read of the original theta. It requires repeatable transport by the same unknown named path holonomies (copies or series composition), and counts determinant evaluations, not graph size.

Normalize U_0 by a common endpoint gauge and put V_i=U_0*U_i in SU(2), written a_i+v_i with v_i pure imaginary quaternion. Given trusted Gram G, all a_i and v_i dot v_j are known. The only unknown term in
Re(V_i V_j V_k)=a_i a_j a_k - a_i(v_j dot v_k)-a_j(v_i dot v_k)-a_k(v_i dot v_j)-det(v_i,v_j,v_k)
is the signed volume. We show that ANY real linear form of the rooted volumes is one physical determinant of a positive connection operator on a bouquet of triangles with one marked root.

## Single leaf
One triangle contains common root 0 and private vertices 1,2. Its offdiagonal blocks around the oriented cycle 0->1->2->0 are -S_1,-S_2,-S_3, respectively; opposite blocks are conjugate adjoints. Here S_j are quaternions represented as complex 2x2 matrices, and diagonal blocks at 1,2 are b I,c I. Eliminate the private vertices. Their 4x4 block has determinant (bc-||S_2||²)^2=Delta² and inverse
1/Delta [[cI,S_2],[S_2*,bI]].
The contribution subtracted from the root diagonal is the scalar
R=(c||S_1||²+b||S_3||²+2Re(S_1 S_2 S_3))/Delta.
This follows because each quaternion plus its conjugate is twice its real part; no determinant formalism over a noncommutative ring needed.

Take b=c=3, S_1=t V_i, S_2=V_j, S_3=V_k, with 0<t<=1. Then Delta=8, R=(3t²+3+2t Re(V_i V_j V_k))/8. The private diagonals exceed the weighted degrees (at most 2), so positive diagonal masses are physically sufficient. Swapping j,k reverses the unknown volume and preserves the known scalar and dot terms.

## Arbitrary row in one determinant
Given coefficients h_{ijk} for increasing triples, choose H=max(1,max |h|). For every nonzero coefficient put one leaf triangle with t=|h|/H, order its three holonomies so the volume sign is sign(h), and share only the marked root. The full operator is Hermitian, with root diagonal a I. Choose a larger than the weighted root degree, e.g. degree+1, so the massive connection Laplacian is positive definite and its scalar Schur complement is positive. Private blocks of distinct leaves are independent, so
det L_mass = 8^(2J) [a-sum_leaf R_leaf]^2
where J is the number of nonzero coefficients. From the unique positive square root recover sum R. Subtract the known norms and scalar/pair terms; the unknown portion is -1/(4H) sum h_{ijk} det(v_i,v_j,v_k). Hence one physical evaluation obtains exactly the one abstract mixed linear chirality row. All weights are positive, including negative coefficients via reversed order. Zero entries mean absent leaves, not nonpositive transport.

The construction uses 1+2J vertices, 3J edges, complex matrix dimension 2(1+2J). A repeated named holonomy may require a path bundle or repeated copy of its two rooted paths U_0*,U_i. Gauge comparisons must use the SAME unknown transport everywhere. The cost is not one ordinary Wilson word and not one read of the original theta. Under this explicit programmable bouquet oracle, the abstract fixed-bank optimum and +2E+F corruption/erasure tariff transfer directly: each determinant yields the desired linear report, and the fixed bouquet subclass has precisely that linear read. The adaptive one-orientation-read result can also use just one leaf after choosing the nondegenerate triple. Counting physical vertex/edge resources separately is essential.

## Archive connections
- [Frozen-apex cactus Boolean block transfer](https://github.com/eliottcassidy2000/math/commit/da631ad996494f3f702a80f536f899181609e8e7): independent blocks have exactly one common root. Instead of intersecting feasible masks, elimination adds scalar root costs.
- [Odd seam cycle rooted spectral responses](https://github.com/eliottcassidy2000/math/commit/ecee9d5d4b57a2b575f83bdbcdf5c2585a326da0): the odd cycle preserves information forgotten by the edge products; here the odd triangular seam pays the quaternion alternating sign.
- [Minimum integral rooted tournament seam basis](https://github.com/eliottcassidy2000/math/commit/c1cd8ed93262121b51740a1fac1614615fbd63d5): literal marked seam presentation is needed, rather than arbitrary linear algebra without a physical shared label. Our coefficients can be rational if the original mixed row is rational.

This gives a physical interface for the existing low-dimensional mixed chirality banks, not new abstract topological cutoffs or unconditional number-theory proof.
