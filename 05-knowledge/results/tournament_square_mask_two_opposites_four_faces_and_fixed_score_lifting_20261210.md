# Two opposite pairs and four faces give the exact square-probe maximum

December 10, 2026. Simplify [Gauss's capacity-limited square probe](tournament_square_mask_circulation_exact_range_regular_tournaments_20261210.md) and extend the quotient lifting beyond regular boards. For regular tournaments with cyclic corner populations \(a,b,c,d\), the exact maximum is
\[
 \boxed{\min\left\{
 ab+cd,\ bc+ad,\ 
 ab+ac+bc,\ ab+ad+bd,\ ac+ad+cd,\ bc+bd+cd
 \right\}.}
\]
The first two comparisons are the opposite pairs of sides; the other four are the complete triangle capacities of the four tetrahedral faces. None of the six expressions is redundant. The attainable scores are all integers of the given parity from minus this value to plus it, as in the preceding circulation theorem.

For example \((1,3,3,2)\) makes the first expression uniquely minimal; its rotations give the other opposing pair. A corner of size \(4\) with all other corners of size \(1\) makes the face of the three small corners uniquely minimal, giving each of the four face types.

## Reducing the dual to six observables

Use the six undirected edges in order \(01,02,03,12,13,23\), with forward skew weights \((1,0,-1,1,0,1)\) in this increasing-label orientation. Centering the two masks gives the objective \(\tfrac12\sum_{i<j}w_{ij}F_{ij}\), and the balance constraints are zero divergence. The exact dual from the circulation theorem is
\[
 \frac12\min_p\sum_{i<j} a_i a_j|w_{ij}+p_i-p_j|.
\]
Pin \(p_0=0\). An optimum occurs at an intersection of three independent break hyperplanes \(w_{ij}+p_i-p_j=0\), i.e. at a spanning tree of the complete four-vertex comparison graph. To see this, if fewer independent hyperplanes are active, move along a null direction for the active constraints. The loss is affine in a neighborhood of the optimum in that direction and must have zero slope; one can continue to a new break hyperplane without increasing the loss. The full graphic difference arrangement has no nonzero direction parallel to all its hyperplanes, so this process reaches a spanning tree. Capacities zero cause no problem.

Propagate \(p_j=p_i+w_{ij}\) along the tree. The sixteen spanning trees yield ten distinct linear forms after dividing by two: the six in the box and the four forms \(ac+bd+2x\) for \(x\) one of \(ab,bc,cd,ad\). This can also be seen by distinguishing the two diagonal edges in each tree. For example when \(x=ab\), subtract the adjacent face expressions \(ab+ac+bc\) and \(ab+ad+bd\) from the extra form. The differences are \(b(a+d-c)\) and \(a(b+c-d)\), which cannot both be negative. Hence at least one face always beats that extra form; rotation disposes of the other three.

## The same quotient is exact for near-constant vertex scores in each corner

Fix a labeled integer outdegree target \(d(v)\) at every vertex (not necessarily a regular vector), with max minus min at most one **within each corner**. For a corner \(i\) of size \(a_i\), let
\[
 b_i=\sum_{v\ {\rm in}\ i}\big(2d(v)-(n-1)\big).
\]
There is an exact equivalence between realizations and the feasible aggregate flows in the following sense: **every** integer corner flow \(X_{ij}\), with \(0\le X_{ij}\le a_i a_j\) and signed divergence \(b_i\) for \(F_{ij}=2X_{ij}-a_i a_j\), lifts to a tournament with the prescribed vertex scores. Necessity follows by summing signed degrees. For sufficiency, use the pairwise balanced bipartite constructions of the regular case: across all corner pairs the outside outdegree at each corner can be made to differ by at most one. Its mean is
\[
 \frac1{a_i}\sum_{v\ {\rm in}\ i}d(v)-\frac{a_i-1}{2},
\]
by the prescribed divergence. Place the high external degree values on the vertices with high target degrees as far as possible (permute all external assignments together at that corner, which does not change the other endpoints' counts). Since each of the two degree vectors has spread at most one, maximal alignment makes their difference have spread at most one. That difference is the needed inside degree vector, of mean \((a_i-1)/2\); it is regular for odd \(a_i\), or half-high and half-low for even \(a_i\). The standard regular or near-regular internal tournament realizes it. Empty corners can be discarded.

In particular the only feasibility checks on the target scores are the corner multigraph orientation checks: \(\sum_i b_i=0\) and
\[
 \left|\sum_{i\in S}b_i\right|\le \sum_{i\in S,j\notin S}a_i a_j
\]
for each union of corners. The required aggregate outdegree at each corner is automatically integral. To prove these checks suffice, in a flow network give each corner-pair edge its multiplicity and send each unit to one of its two endpoints, the endpoint selected as tail. The subset constraints are exactly the capacity cuts for matching the required tail totals; use integer max flow.

For the scalar, define \(r=K\mathbf1\) from the given degree vector and
\[
 z_{\mathrm{ctr}}=u^{\mathsf T}Kv-\tfrac12 (u-v)^{\mathsf T}r.
\]
This is the centered-mask read. Its upper endpoint is the same circulation dual with the linear correction,
\[
 \max z_{\mathrm{ctr}}
 =\frac12\min_{p_i\in\{0,1,2,3\}}
 \left(\sum_{i<j} a_i a_j|w_{ij}+p_i-p_j|-\sum_i b_i p_i\right).
\]
The potential argument is unchanged: the signed divergence changes only the constant term and a positive-gain residual cycle would still improve an optimum without changing any prescribed score. The lower endpoint is minus the upper endpoint for weights \(-w\). Restore the displayed degree offset to obtain ordinary readouts. Between the resulting ordinary endpoints, all integers of the right parity occur: fixed-score orientations are connected by directed triangle reversals and each reversal changes the score by zero or two, since the degree offset stays fixed. Thus the formula gives the entire exact range even when its two sides are no longer symmetric.
