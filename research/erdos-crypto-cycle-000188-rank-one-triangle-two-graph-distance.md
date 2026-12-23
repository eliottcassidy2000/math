# Cycle session 32/223 — 000188: nearest two-graph to a rank-one triangle sign tensor

Start 157, current 188, next 189. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca) notes that products of pair signs around all triangles have a deterministic tetrahedral relation, unlike free triangle signs. We study exact finite geometry of that relation and a single-label rank-one perturbation. No planted-clique solver, PCA reduction, or security application is attempted.

Write signs as bits. For each unordered physical edge let a_ij∈F2; the triangle register is c_ijk=a_ij+a_jk+a_ik. A rank-one sign tensor on distinct triples, with vertex factors (-1)^b_i, has triangle bit τ_ijk=b_i+b_j+b_k. Let C be the image of the triangle map, the binary two-graph code.

Every c∈C satisfies parity zero on the four triangle faces of each tetrahedron. Conversely these tetrahedral identities characterize C: choose a root 0, gauge a_0i=0, put a_ij=c_0ij, and the tetrahedron identity on 0,i,j,k supplies all remaining triangles. Thus C has dimension C(n−1,2), and each codeword is represented by a unique root-gauged edge array.

The tetrahedron syndrome of τ on {i,j,k,l} equals b_i+b_j+b_k+b_l. At n=4 the rank-one tensor itself belongs to C iff the number of negative labels is even. At n≥5 it belongs iff b is constant, because comparing quadruples with three common labels forces any two other b coordinates equal. This is an exact 4→5 structural change in rank-one triangle patterns.

## A sharp one-mark distance theorem
If there is precisely one negative vertex factor (or precisely one positive factor, by complement), then the nearest two-graph distance is

D_n = C(n−1,2)−floor((n−1)²/4) = floor((n−2)²/4).

For n≥5 the nearest codewords are EXACTLY those represented by a balanced complete bipartite edge graph on the other n−1 vertices in the root gauge at the exceptional vertex. Thus their number is C(n−1,floor((n−1)/2)) if n−1 is odd, or half this binomial if n−1 is even. At n4 there are four nearest words (three balanced cuts and the complete graph on the other three vertices), at n3 the distance is zero.

Proof. Let m=n−1 and gauge at the marked root. Write G for the edge array on the remaining m labels. Every root triangle has target bit one, while all nonroot triangles have target bit zero. Hence its distance to τ is

d(C_G,τ)= C(m,2)−|E(G)|+t_odd(G),

where t_odd counts triples with one or three edges. The maximum of |E(G)|−t_odd(G) is exactly floor(m²/4): delete one chosen edge per ordinary triangle to obtain a triangle-free graph H, with |E(H)|≥|E(G)|−#ordinary triangles≥|E(G)|−t_odd(G); apply Mantel's theorem. The balanced complete bipartite graph attains equality because each triple contains zero or two edges. For m≥4 any equality graph yields a triangle-free H with the maximum Mantel bound, hence H is complete balanced bipartite. If G is obtained by adding even one edge inside a part, each such added edge forms at least floor(m/2)≥2 ordinary triangles with the other part; those triangles are disjoint as counting witnesses for distinct internal edges. Thus #ordinary triangles≥2·#added edges and |E(G)|−t_odd(G)<|E(H)|, contradiction. This forces exactly the balanced cut. For m=3, direct enumeration gives the additional complete graph. All claims concern codewords, not gauge-dependent counts of edge arrays.

In particular a single rank-one changed vertex generates C(n−1,2) flipped triangle bits, but the closest admissible triangle-sign pattern leaves precisely floor((n−2)²/4) residuals. The exact optimizer is a graph cut, not a rank-one approximation to the individual edge values.

## General support geometry and first finite frontier
For k negative factors and m=n−k positive factors, there are exactly k C(m,3)+m C(k,3) nonzero tetrahedron syndromes. Each changed triangle can repair at most n−3 such checks, so distance is at least ceil([k C(m,3)+m C(k,3)]/(n−3)) for n≥4. This syndrome bound is usually not tight, as the single-mark theorem demonstrates. Complete root-gauged enumeration for n≤7 gives the following minimum distances for k=0,…,floor(n/2), followed by nearest-codeword multiplicities:

n4: distances 0,1,0; counts 1,4,1.
n5: distances 0,2,1; counts 1,3,1.
n6: distances 0,4,4,2; counts 1,10,10,1.
n7: distances 0,6,8,5; counts 1,10,25,1.

The enumeration tests all 2^C(n−1,2) edge arrays in the root gauge for each k. It verifies the one-mark theorem independently and suggests further questions for multiple marks; no infinite formula for k≥2 is asserted.

## Three archive routes and peer
- [July S11 two-graph/even-graph equinumerosity](https://github.com/eliottcassidy2000/math/commit/1ee25c7074f17818f34671c2d736a451481ece17): labeled cube coordinates and unlabeled identifications differ. The nearest-word theorem is on the actual labeled triangle code and uses the complete root gauge, not only class counts.
- [July HYP-3803 flip-rank balanced max-cut configuration](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): its isolated balanced max-cut shape attains a different tournament-class objective only at small sizes. Here Mantel's inequality proves that the same balanced geometry is the UNIQUE optimizer for every n≥5 under a precise tensor distance objective.
- [March S201 code/moduli/fiber perspectives](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc): there are two distinct code carriers, score code and triangle-sign code. The tetrahedral boundary enforces only the latter; it is not interchangeable with score-distance estimates.
- Cauchy's current cyclic-window profile loses the order of named run blocks even after retaining every window length. Triangle counts likewise do not retain the named tetrahedron syndrome; to compare rank-one and edge-product tensors, the latter exact relation and its nearest admissible codeword are the decisive extra structure. This is a concrete finite tensor-geometry difference, not a full arithmetic-tensor-geometry or BSD proof.
