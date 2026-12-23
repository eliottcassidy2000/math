# Three-prime arithmetic masks reduce exactly to a bipartite min-cut

Use the [complete 2qr binary mask classification](https://github.com/eliottcassidy2000/math/commit/13329955f12e4c6784b584466329a075243df636). Given arbitrary forced occupied cells in its two CRT sheets, the least mass of a binary superset having vanishing primitive first harmonic can be computed by an ordinary cut problem on q+r vertices (plus two special vertices). This is a finite combinatorial optimization theorem motivated by tournament and matrix geometry.

At each CRT rectangle site let F0,F1 indicate whether that sheet is forced. For a proposed additive difference D=A0−A1, D=+1 is allowed iff F1=0 and costs one; D=−1 iff F0=0 and costs one; D=0 costs 2 if either forced, zero otherwise. These are all minimal local assignments.

First handle row/column stripes: for each row (respectively column), choose independently among the three values of D, minimizing the sum of site costs, and sum the minima. This handles stripes with all three levels.

For the mixed chart write D=x_i−z_j where x_i,z_j∈{0,1}; no restriction to genuinely mixed is necessary, since constant x or z just overlaps the stripe cases. The four site cost types are:

* neither forced: |x_i−z_j|;
* only sheet 0 forced: 2−x_i+z_j with hard inequality z_j≤x_i;
* only sheet 1 forced: 2+x_i−z_j with hard inequality x_i≤z_j;
* both forced: constant 2 with equality x_i=z_j.

These formulas reproduce exactly the three-valued costs above. Thus sum costs consist of constants, unary linear terms, undirected unit cut penalties and hard directed implications. Place node on source shore for bit1, sink shore for bit0. An implication A≤B is handled by a directed arc A→B of capacity M, with M greater than any finite candidate cut variation; unit disagreement is two opposite capacity-one arcs (exactly one crosses). A positive unary w x is an arc x→sink of capacity w; a negative unary −w x is source→x capacity w minus the constant w. Choose M=10qr+1, which is more than sufficient since finite edge/unary capacities total ≤4qr. A feasible cut always exists (all bits zero gives D=0 everywhere). The min-cut value plus stored constants equals the least cost for the mixed chart. Taking min of that and the two stripe costs proves exactness. No enumeration of 2^q+2^r subset splits is required. For N=2^a q^b r^c the independent residue fibers give separate cuts by prior cyclotomic slicing.

Example at clock30: take q=3,r=5, force in sheet0 the four cells of row0 at columns1..4, and in sheet1 the two cells of rows1,2 at column0. The genuine mixed cut x=(1,0,0), z=(1,0,0,0,0) gives the occupied six cells exactly, achieving the forced-set lower bound six. Best row stripe costs nine; best column stripe eleven, by independent row/column minimization. The extra three-prime geometric freedom strictly improves the two-stripe solution.

For consecutive forced clock sites (unlike this two-shore pattern), the ordinary even-grid harmonic lower bound already gives min(2m,N), attained by antipodal copies because N is even. So the genuine mixed gain needs a named nonconsecutive forced geometry. This links the exact model to the old distinction between ordinary edge-count and named tournament ports.

Roots: prior graph matching/Hall cut transport in tournaments, F=U+S binary divisor matrix, and the Mac Lane mixed three-shore equality closure. This is an example of a tensor-like arithmetic constraint becoming a cut capacity, not a solution to Andrica or general complexity classes.
