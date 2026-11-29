# Two-sheet returns, Petersen unit flips, and the last Moore trade

**PROVED:** In the arbitrary-permutation reciprocal chart, a nonzero-square
board with at most 215 squares cannot become a degree-57 Moore graph by
changing fewer than **37 branch matchings**, if the final board is
triangle-free and the root neighborhood is kept. The obstruction is
conditional on the chart, not a nonexistence result for degree 57.

**FINITE-EXACT:** One added vertex gives a Petersen-marked single-edge flip
\(48{,}903\leftrightarrow48{,}905\) with all 20 cyclic wedges preserved.
The midpoint is \(48{,}904\equiv16\pmod{24}\). With a common attachment
of the extra vertex, the original ten-vertex difference \(+26\) becomes
\(-2\). Unlike a uniform clone, an apex has independent choices at its ten
contacts. This is an exact phase witness, not a crossing at the exponent-61
perfect number.

## 1. A return that distinguishes a 3-cycle from a 6-cycle

For \(f(x)=x^2+c\) and two marked orbits \(x_i,y_i\),
\[
 x_{i+1}-y_{i+1}=(x_i+y_i)(x_i-y_i).
\]
When a third return preserves or exchanges the ordered pair, the product of
the three sums is respectively \(+1\) or \(-1\). At \(c=-29/16\) the
rational period-three cycle \((-1/4,-7/4,5/4)\) returns pointwise. There
is also a convenient comparison in the *same* quadratic field as the six-cycle:
the two conjugate fixed points \(1/2\pm\sqrt{33}/4\) have sum one and return
in place. At \(c=-71/48\) the first three iterates starting at
\(-1+\sqrt{33}/12\) are
\[
 -1+\sqrt{33}/12,\quad -1/4-\sqrt{33}/6,\quad -1/2+\sqrt{33}/12.
\]
The third iterate is the starting point's conjugate. The trace factors are
\(-2,-1/2,-1\), whose product is \(-1\), and all six points are distinct.
These computations are unconditional. [Stoll's paper](https://doi.org/10.1112/S1461157000000644)
distinguishes this quadratic example from its conditional exclusion of
*rational* period six.

Under the same involution the functions on the two marks have a constant
part and a difference part. Return acts trivially on the first; the second
records the sign. A two-sheet matching lift obeys the same rule: the product
of the three edge signs is \(+1\) for two triangles and \(-1\) for a single
hexagon. This is the direct connection, not a numerical equality with the
wedge fraction. At odd degree \(d\) nearly balanced orientation splits the
\(d\) incident edges as \((d-1)/2,(d+1)/2\) and makes fraction
\((d+1)/(2d)\) of the wedges directed. In degree 57 this is \(29/57\).
The scale \(71/32=(3/2)|-71/48|\) alone does not determine a return.
The attached Jaswal paper, *Infinitely many elliptic curves with torsion
Z/2Z × Z/4Z and rank at least six*, likewise uses quadratic twists to
separate new points from the original rank-three family. The analogy is
the decomposition into characters, not a rank transfer to graph theory.

## 2. The constant term can rule out searches in advance

Suppose a quotient of the reciprocal board really admits pairs of sheets
and every strip commutes with the simultaneous exchange. At the quotient
edge \(e\) write \(z_e\in\mathbb F_2\) for its exchange bit. For a projected
simple cycle \(C\), the lift returns on the original sheet precisely when
\(\langle z,C\rangle=0\). Short physical cycles project to simple cycles:
their branches are distinct, because a matching cannot supply two different
neighbors in the same branch at a vertex.

Prescribe no triangles, hence require \(\langle z,T\rangle=1\)
for every projected triangle. Include any fixed edge bits in the same
linear system. If consistent, write its affine space as \(z_0+K\).
The exact physical square count is
\[
 Q(z)=\sum_{C\text{ a projected square}}\bigl(1+(-1)^{\langle z,C\rangle}\bigr).
\]
Averaging over \(z_0+K\) leaves the constant term and exactly the characters
in \(K^\perp\). More importantly, a projected square in the row span with
forced even return contributes **two squares in every lift**. For example,
two projected triangles sharing an edge, with the other four edges forming
a square, force even return on that square. No sign search can remove it.
A left-kernel vector with odd right-hand-side sum is a compact certificate
against satisfying triangle- and square-freeness together; this also detects
joint obstructions not forced by any one square alone.

A spectral check complements the binary one. The signed leaf adjacency
\(B\) on the 1,596 quotient vertices is the action on differences within
pairs. An exact degree-57 board would give \(B^2+B=56I\) there, since the
all-ones term and head terms vanish. Its eigenvalues would be \(7,-8\)
and the trace zero since each strip is between branches. But
\(15m_+=8\cdot1596\) has no integer solution. This recovers the
[primitive-transport obstruction](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md)
for this paired-sheet model. It does not rule out the unrestricted
reciprocal chart.

There is also an exact even/odd defect split. Let \(P\) be the ordinary
quotient leaf adjacency. Let \(J_\times\) have ones just between distinct
branches. Put \(E_+=P^2+P-56I-2J_\times\) and \(E_-=B^2+B-56I\).
At a quotient pair in distinct branches, let the numbers of direct or
two-step routes with the two return parities be \(a,b\). These entries
are \(a+b-2,a-b\), respectively. No triangle means the direct route,
when present, collides with no other route in its sheet. The unordered
quotient pair contributes \(\binom a2+\binom b2\) to the physical
square census after the number of source sheets (two) cancels the
number of diagonals (two). Summing and using zero total excess
\(a+b-2\) gives
\[
 Q=\tfrac18\bigl(\|E_+\|_F^2+\|E_-\|_F^2\bigr).
\]
Both matrices vanish on within-branch blocks: the off-diagonal entries
are zero by matching injectivity, and each diagonal square term is 56.
So improving only the signs cannot cure an even-mode load defect.

## 3. How many reciprocal matchings can the last trade change?

Fix a hypothetical exact degree-\(d\) Moore chart \(G\), and compare it
with a triangle-free reciprocal chart \(G'\) on the same root chart. Work
backwards from \(G\). Let \(s\) be the number of different strips and
\(m\) the number of edges inserted relative to \(G\). Each changed bijection
differs in at least two rows, so \(m\ge2s\). Every changed strip touches
another changed strip: for any inserted \(xy\), the unique old length-two
path \(xzy\) has to lose an edge. Its two edges are in other strips
incident to the strip of \(xy\), and \(z\) is in a third branch. Indeed a
leaf has only one neighbor in any other leaf branch and none in its own.

Let the branches for this inserted \(xy\) be \(i,j\), and let \(k_0\) be
the branch of the common neighbor \(z\). In \(G\), there are \(d-1\)
length-three paths between \(x,y\), by the Moore adjacency identity
\(A^3=dA-(d-1)I+(d-1)J\). Exactly two use heads, one at each end;
the other \(d-3\) have internal branches outside \(i,j,k_0\). Here
branch \(k_0\) is excluded because an internal vertex there would be
\(z\), causing a triangle at one endpoint. An internal leaf in \(j\)
adjacent to \(x\) could not be followed by another leaf adjacent to
\(y\), as the matching from that branch to \(j\) would force its
neighbor in \(j\) to be both that internal leaf and \(y\); similarly
for branch \(i\). No distinct paths share a first interior vertex:
there is at most one two-step route from that vertex to \(y\).
Likewise for the last interior vertices. There is one neighbor of
\(x\) and of \(y\) in each remaining branch. Thus these paths give a
permutation \(k\mapsto\pi(k)\) of the remaining \(d-3\) branches,
with no fixed point.

The strip \(ij\) and the compulsory strip breaking \(xzy\) hit none of
these \(d-3\) paths. A remaining strip can hit two paths only if it
is an interior transposition \(\pi(k)=l,\pi(l)=k\). The two paths
then form a genuine old six-cycle on six distinct vertices. This is
the exchange that doubles the return. For a fixed \(xy\), write \(D\)
for the number of changed strips that really hit two paths, and \(H\)
for the number of other changed strips that hit at least one (here "hit"
means actually delete an old path edge). The \(D\) double-hit strips
are pairwise disjoint as branch edges. Each needs an adjacent changed
strip. Neither \(ij\) nor the compulsory strip touches any of them.
Each of the \(H\) single-hit strips can touch at most one: a strip
touching two of these transpositions would join branches from different
orbits of \(\pi\) and thus could not be used by a path. The remaining
\(s-2-D-H\) strips can touch at most two. Consequently
\[
 D\le H+2(s-2-D-H),\qquad H\le s-2-D.
\]
Even allowing repeated hits on the same path, the number destroyed
is at most \(2D+H\), hence at most
\[
 \min\{s-2+D,\ 2(s-2)-D\}\le \left\lfloor3(s-2)/2\right\rfloor .
\]
Every surviving old path closes to a square in \(G'\) with exactly one
new edge, so the census over inserted edges does not double count.
Therefore
\[
 Q(G')\ge m\max\bigl(0,d-3-\lfloor3(s-2)/2\rfloor\bigr).
\]
For \(d=57\) and \(2\le s\le36\) the lower bound is at least 216:
the concave quadratic \(2s(57-3s/2)\) has value 216 at both ends.
This strengthens the [two-strip barrier](../moore57_marked_strip_trade_barrier_20261129/README.md).
At \(s=37\), \(Q\le215\) requires some inserted \(xy\) with at most two
surviving old paths. For that edge the inequalities force \(D=17\)
or \(18\). This supplies a concrete branch-permutation filter even at
the first allowed trade size.

The replay checks **all 31,500** unordered cross-branch nonedges and
roots in Hoffman–Singleton: each internal branch permutation is a
single 4-cycle, with no transposition. If that absence extended to
degree 57, the bound would rise to **55 strips**, by setting \(D=0\)
and using \(Q\ge 2s(56-s)\) for \(2\le s\le54\). The extension of this
absence is open.

## 4. From a wedge-preserving flip to a Collatz fork

The earlier [Petersen unit flip](../moore_square_trades_20261129/PETERSEN-SPECTRUM.md)
had midpoint 11,866, hence \(2\bmod 8\). Here the fixed original Petersen
support is still on vertices 0–9. Use the eleven outgoing bit rows
\[
 (1426,1924,1609,1299,166,15,1339,1644,1716,1145,48).
\]
Reverse the arc on \(\{3,7\}\), a Petersen edge, to go from 48,905
down to 48,903. Both completions have 20 directed cyclic wedges on
the fixed Petersen support. Reading in the increasing direction,
the ordinary odd-cycle pack coefficients change by
\((-27,+4,+5)\) at pack sizes 1,2,3. Thus
\(2(-27)+4(4)+8(5)=2\). The extra vertex carries a nontrivial
part of the compensation, not merely a common scaling.

The constructive search uses a cut tensor. For a given ten-vertex
core let \(L_i,R_j\) count full paths ending at \(i\), starting at \(j\),
and let \(C_{ij}\) count ordered two-path covers of the core whose first
path ends at \(i\) and second begins at \(j\). **No \(i\to j\) arc
is needed:** the apex supplies the bridge. If it beats precisely the
set \(S\), the count on the extension is
\[
 \sum_{i\notin S}L_i+\sum_{j\in S}R_j+
 \sum_{i\notin S,\ j\in S}C_{ij}.
\]
Subtract the tensors for the two orientations to select gap two.
Here the subset is \(S=\{4,5\}\). Deleting the apex gives counts
14,185 and 14,211, so looking only for unit gaps before attaching
the apex would miss this witness.

For \(M\equiv16\pmod{24}\), set \(L=M-1,U=M+1\) and let \(T_\pm\)
mean the odd part of \(3x\pm1\). The valuations for \(T_+\) are
\(1,2\) respectively; for \(T_-\) they are \(2,1\). Therefore
\[
 T_+(L)=2T_+(U)-3,\qquad T_-(U)=2T_-(L)+3 .
\]
In the certificate the two pairs are \((73355,36679)\) and
\((36677,73357)\). Also \(L\equiv0\) and \(U\equiv2\pmod3\).
The lower endpoint has no integral odd predecessor for either odd map;
the upper allows only odd division exponents in the \(+\) inverse and
even exponents in the \(-\) inverse. The original 11,866 midpoint
instead gives \(T_+(U)=2T_+(L)+3\). These are genuine affine phase
laws, not claims that the Collatz maps act on the tournament metagraph
or that matching a phase fixes an absolute count.

Run `python3 replay.py` for exact rational returns, the
Hoffman–Singleton test, the 37-strip inequality check and independent
path counts and odd-cycle packs for the two Petersen certificates.
