# Erdős #151: strict square–pentagon cover bound by opposite-edge return

**Theorem (fully pinched cubic degree-nine reduction, not unrestricted #151).** The square-cluster bound of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/63d5c908268a05b5e2bac4ccb6f87e284ae10f61) is never attained. If \(N,S,T\) count module sites, literal squares and pentagons, respectively, then
\[
N\le 2S+5T-1.
\]
The proof is local at the third connector of a nonsquare vertex. It does not assume bipartiteness.

## 1. The equality geometry is a ladder
Use the exact ledger \(2S+5T-N=(2S+2c-N_Q)+(I-2c)+Y\) from the linked theorem. If equality holds, each square cluster has an ordering beginning with one square and adjoining every subsequent square along an edge with exactly two new vertices. Indeed each step can add at most two and the total reaches this bound. In a cubic graph the two attachment endpoints then become degree three. Starting with a single square, the first added square makes a two-square ladder; the only remaining internal edges with both endpoints of degree two are its two end rungs. Induction gives a ladder for every cluster, including a one-square ladder. Every available external port is at an end vertex, and that vertex belongs to exactly one square.

Each cluster meets a single pentagon along exactly one edge, because \(I=2c\) and each meeting consumes at least two vertex incidences. Since the shared endpoints must each have an edge outside the cluster, the shared edge is an end rung. Both those ports are spent on the pentagon. The other two ports are outside every pentagon. Also \(Y=0\) and \(I=2c\) imply all pentagons are mutually vertex-disjoint. A pentagon can use at most two disjoint shared end rungs, so it has at least one vertex \(V\) on no square.

## 2. The third connector has a forced named center
Write \(P\) for the unique pentagon through \(V\), and \(i=UV\) for the third edge at \(V\), not on \(P\). It belongs neither to a square nor to a pentagon: any such cycle would contain \(V\), contrary to the choice of \(V\) and uniqueness of \(P\).

Apply the [radius-zero return dichotomy](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6). Both named returns beginning through \(V\) at the physical corner \(i\) must hit the unique extra center \(x\). A high return would make a square through \(V\); a known low return would give a triangle, square through \(V\), or pentagon containing \(i\). These are all prohibited. The two middle paths have distinct intermediates and arrive at different ends (same end would make a square through \(V\)). The edge \(x\) therefore is exactly the opposite edge of \(P\): the two length-two paths from \(V\) and \(x\) make the unique pentagon. There is no freedom to change this center when switching shores.

If \(U\) belongs to no square, its own unique pentagon leads by the same argument to an opposite edge equal to \(x\). This would make the two pentagons intersect. Hence they are the same, impossible because \(i\) would then be a chord of a pentagon in a triangle-free graph (or it would be on \(P\)).

Consequently \(U\) is a square-cluster port. It cannot be on a pentagon: a port on a pentagon has its unique exterior edge on that pentagon, and \(i\) is that exterior edge because \(V\) is not square-covered. Thus \(U\) is on a unique square and on no pentagon.

## 3. The opposite shore cannot spend the center or both low returns
Neither return from \(i\) through \(U\) can hit \(x\). Its middle path would be \(U,w,a\), where \(a\) is an endpoint of the opposite edge \(x\). The original pentagon supplies \(V,b,a\). Together with \(UV\) this gives a pentagon through \(U\) if the five vertices are distinct. They must be distinct: \(U\) is outside \(P\); \(w=V\) would backtrack on \(i\); \(w=b\) gives triangle \(UVb\). No other repetition is possible in the two simple length-two paths. This contradicts \(U\) lying on no pentagon.

No return through \(U\) can be high (that would give a square containing \(i\)). All ordinary closers at \(i\) are distinct, since \(i\) belongs to no square, so no unmarked low arm is available. Both returns must therefore be known low. But the [four-phase private-square test](https://github.com/eliottcassidy2000/math/commit/aff77e9242f65441d1ba3043e7610ef703c4ec7b) applies to this particular port: all known-low returns must close using the unique square through \(U\), since \(U\) is on no pentagon. The two directions require the actual matching on the first square edge to be respectively square-preserving and cross-paired (and conversely for the other incident square edge). They cannot both be low. Only the uniqueness at \(U\), not at the other three square vertices, is used in this phase computation.

Contradiction. Thus the integer ledger is strictly positive.

## Scope and archive mechanism
A useful stronger local rule: the off-pentagon third edge from a square-free vertex on a unique pentagon cannot reach a vertex belonging to exactly one square and no pentagon. This is an opposite-edge obstruction rather than a parity census. The full repeated-cycle and partial-pinch regimes remain open.

Three historical mechanisms: [split-complex trace ladder](https://github.com/eliottcassidy2000/math/commit/f018aa79e5a2c13de34fe8c4750e5040607a61f2) (equality leaves only end ports); [opposite-edge integral clutch](https://github.com/eliottcassidy2000/math/commit/cf082e10c2d9432b770ed7651d77ed5935d89523) (one named center shared by two shores); [pentagon parity via second-order tournament scores](https://github.com/eliottcassidy2000/math/commit/9fb167b45db1fed307789bb828ed2d796b5cacd3) (compare the two directions, not the aggregate phase).
