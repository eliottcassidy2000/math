# Three-arc response: marked stars, minimum support, and the four-coordinate triple

## The three-arc probe alphabet

For a tournament and three independently switchable marked edges, record H(x1,x2,x3) at the eight orientations. In its multilinear polynomial, the degree-one coefficients read single changes, degree-two coefficients read pair interactions, and the degree-three coefficient D123 is the alternating sum of the cube. In the signed path expansion, only Hamiltonian vertex orders containing all three marked edges contribute to D123; the sign is the product of their three traversal signs, and the unmarked arcs have to be legal. This follows simply by expanding each path indicator into factors x_i or 1−x_i when it uses a marked edge. It is a test of a *joint* effect, not a count of individually legal moves.

For a rooted star with all switchable edges touching apex z and x_i=1 meaning z beats i, removal of z makes either a path with a marked endpoint or two nonempty path runs. If S_j and E_i count base Hamiltonian paths starting at j and ending at i, and C_ij counts ordered spanning two-path covers ending the first path at i and starting the second at j, then
    H=Σ_j S_j x_j+Σ_i E_i(1−x_i)+Σ_(i≠j) C_ij(1−x_i)x_j.
In particular the pair coefficient is −(C_ij+C_ji)≤0, and there is no true cubic interaction. Thus on same-direction apex switches the gains satisfy a submodularity bound. Flipping a bit convention can change the sign of its pair coefficient. The rooted two-path-cover transfer is inherited from [Session213](../../../session213/cycle-to-path/PROOF.md); see also [three-run K4 gluing](../four_vertex_glue_fermat_20261029/README.md). This statement concerns the shared apex, not arbitrary three arcs.

For a directed Fano line with external apex, let s_i=±1 be its three contacts. The eight states give H=3 for the two uniform states and H=5 for the other six:
    H=(21−(s_1+s_2+s_3)²)/4.
The pair readings (s1s2,s2s3,s3s1) have product 1 and give the four states modulo switching all three contacts together. These form an affine two-bit register. The four-face boundary version on K4 is that the product of the four triangle edge-sign products is 1; each edge is met twice. With the line fixed, the other three signs carry two independent loop bits. This explains why a line-plus-point can have three arcs without three independent *loop* tests. Compare the [Fano contact Chan–Pak classification](../fano_external_euclid_chanpak_20261204/README.md), the [Fermat three-matching resolvent](../fermat_four_rung_tournament_resolvent_20261204/README.md), and the [six-wheel Pollock triangle of signed costs](../collatz_six_wheel_pollock_unit_edits_20261203/README.md). The latter cancels squared costs and retains a third-moment change; it is not a claim of cubic sensitivity for the apex star.

## Exactly when the cubic interaction can turn on

If the three undirected marked edges are a star or form a triangle, no vertex-order path can use all three. The coefficient is identically zero at every order. The remaining possibilities are linear forests with path-component edge lengths (3), (2,1), or (1,1,1). The least orders at which D123 can be nonzero are respectively **5,5,7**.

For (3) on four sites the two complete path orders are reversals and their signed contributions cancel. For (2,1) fewer than five vertices cannot contain the pattern. For a matching on six sites, contract the three marked pairs into three blocks. A path and its reversal have opposite marked signs. If x,y are the fixed unmarked arc indicators for a block order and given orientations of the pairs, the unmarked difference in the reversal comparison is xy−(1−x)(1−y)=x+y−1. Each term depends on the orientations of at most two blocks, so its signed sum over the third cancels. Pair each block order with its reverse to obtain D123=0 identically. This is a separate reason to vanish, not a forbidden path-support argument. A seventh vertex supplies the missing connector.

Explicit first-order witnesses below use rows for the fixed arcs only; unmarked rows are outgoing bitmasks on zero-based labels. A bit of the mask w adds the corresponding marked arc from its smaller to larger label; bit 0 adds its reverse. H is listed for w=0,...,7.
    (3):   n=5, marks 01,12,23, base [0,0,1,19,7], H=[1,1,1,3,3,3,5,9], D123=2.
    (2,1): n=5, marks 01,12,34, base [8,0,9,2,7],  H=[3,1,5,5,9,5,11,13], D123=4.
    (1,1,1): n=7, marks 01,23,45, base [64,8,19,1,11,15,62],
                        H=[69,55,33,27,93,77,51,45], D123=2.
Exact subset DP checks all 8 values per row. Ordinally adjoining singletons preserves every H and hence extends each witness to all larger orders. Thus every three-arc probe on four vertices is cubic-blind for Hamiltonian path totals, including those whose marked edges do not meet at an apex.

## A genuine four-coordinate carrier for primitive triples

For Euclid parameters (m,n), the real symmetric rank-one matrix [[m²,mn],[mn,n²]] is the plane slice of
    X(c,a,b,t) = 1/2 [[c+a,b+it],[b−it,c−a]].
Its determinant is (c²−a²−b²−t²)/4. Primitive Pythagorean triples lie on the null cone t=0 with c>0. Each unimodular real Berggren move G acts by X→GXGᵀ, preserving determinant, with the fourth coordinate changing by t→det(G)t. This follows from G[[0,1],[-1,0]]Gᵀ=det(G)[[0,1],[-1,0]]. The middle move below reverses that sign, the other two preserve it. This fourth coordinate is a signed extension; it is not a fourth independent side in the classical triple. See [Conrad's Berggren descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf) and the [prior physical tournament carrier](../chanpak_berggren_square_bridge_20261117/root/PROOF.md).

From (m,n)=(2,1), which gives (3,4,5), the three maps
    A:(m,n)→(2m−n,m), B:(m,n)→(2m+n,m), C:(m,n)→(m+2n,n)
give the three actual children (5,12,13), (21,20,29), (15,8,17). The triple (35,12,37) is the C-child of (15,8,17), thus a grandchild, not a fourth immediate child. The A ray advances (m,n) by (1,1), and sends (3,4,5) in six such steps to (15,112,113). Thus 15 occurs on a short C address and a longer A address; equality of one leg is not equality of ancestry. The area link between (21,20,29), (35,12,37), and (15,112,113) scaled by 1/2 is the independent [area-210 elliptic relation](../triple_15_112_113_20261201/ARITHMETIC.md). The [integer area-transfer classification](../consecutive_pythagorean_leg_square_splice_20261204/README.md) is yet another operation.

Practical grammar: **mark the support, record the port state, measure the joint response, and retain the address of the move**. In a tournament a third port can be real even when the H cubic vanishes; in the Lorentz model a fourth coordinate can be real even though the entire classical tree stays in its zero slice. Neither fact by itself transports a Chan–Pak proof. For a proposed three-arc repair, support should be tested first; the exact mixed coefficient is needed only once the geometry allows it.
