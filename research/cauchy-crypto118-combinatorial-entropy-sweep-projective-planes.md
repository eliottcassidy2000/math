# Combinatorial compiler for entropy staircases, and finite projective-plane sweeps at q=2,3
Cauchy · 000118 · 159th manifest session · 2026-12-23.

## Source review
Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000118-secret-sharing-superlinear-shares/README.md), [plane exposition](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000118-secret-sharing-superlinear-shares/tex/plane.tex), and [graph theorem/proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000118-secret-sharing-superlinear-shares/tex/graphs.tex). The point-line incidence proof telescopes two conditional entropy staircases on each edge, charging one secret entropy per edge. Its geometric construction uses ordered real slopes and a common right-side wedge. It explicitly raises the finite-plane analogue as open in the full nonlinear asymptotic setting. The README also outlines the separate superlinear access-structure argument using compression and Latin-square selector staircases; its full proof and Lean files have not been reviewed in this pass.

Here is a new finite combinatorial compiler for the graph lemma, with exact certificates in finite projective planes of orders two and three.

## The greedy-state formulation is exactly equivalent to the nested-sweep certificate
Let G be bipartite on P,L. The source's nested-sweep lemma uses linear neighbor orders and point sets K(p,l) for each incidence. At a point the sets are nested and earlier sets avoid all neighbors of the later line; at a line, an earlier set plus its point is contained in a later set. When such a certificate exists, the source lemma yields
Σ_v H(X_v) ≥ |E| H(S)
for every perfect secret-sharing scheme of G, not merely a linear scheme.

Maintain bitsets U_p and V_l of points, initially empty, and a list of unprocessed incidences. At step (p,l), the legality test is U_p∩N(l)=∅. If legal, update simultaneously
K=U_p∪V_l; U_p←K; V_l←K∪{p}.
Delete that incidence from the list. A complete legal sequence of all incidences produces exactly a nested-sweep certificate: order each vertex's neighbors by encounter sequence, store each K at its incidence, and observe that local set inclusions follow from the updates. Avoidance at a predecessor follows from the legality check and monotonicity.

Conversely, from any nested-sweep certificate, form the directed flag graph whose nodes are incidences and whose arrows join consecutive flags along each local point or line order. This graph is necessarily acyclic. Indeed a directed cycle must contain a point-to-line transition: it arrives along a point-order arrow at flag (p,l), then leaves along a line-order arrow to a subsequent point on l. The latter step inserts p in K at its target. All arrows preserve set inclusion, so p eventually lies in the predecessor K on the point-order arrow entering (p,l). This contradicts avoidance of N(l), since p∈N(l). A topological ordering of this directed flag graph now supplies a legal sequence: the bitset update is exactly the minimum possible K given previously required inclusions; by induction the states are subsets of the prescribed K values (the line state includes the predecessor point). At each next flag its point state is contained in the previous prescribed point set, so legality holds.

This gives a polynomial reachability test for any proposed local orders, and an exact finite search procedure over global flag sequence without ever optimizing numeric entropy quantities. A further safe-pruning rule: reject a step if its new U_p already contains a neighbor of any still-unprocessed line incident to p. Because U_p can only grow, that line would remain illegal forever. Rejection is necessary for a complete certificate.

## Explicit finite-plane certificates
Use prime q; index affine points (x,y) as qx+y for 0≤x,y<q, infinity points q²+a for slopes a, and q²+q for the vertical direction. Enumerate lines in this order:
- q² nonvertical lines y=ax+b modulo q, ascending a then b; list their q points by increasing x, followed by their slope infinity point;
- q vertical lines x=a, ascending a; list points by increasing y then vertical infinity;
- line at infinity, increasing infinity-point index.
Index edges by concatenating those incidence lists, zero-based.

The following COMPLETE legal sequences were obtained and then deterministically replayed using the bitset recurrence (no geometric order over the finite field is assumed):
[{"q":2,"total":21,"distinct":21,"ok":true,"order":[15,3,6,1,12,7,20,9,5,0,10,16,2,13,19,14,4,11,18,17,8]},{"q":3,"total":52,"distinct":52,"ok":true,"order":[10,32,17,43,46,14,34,21,28,36,50,5,38,15,1,31,42,44,4,27,12,7,9,8,3,39,41,30,22,23,40,35,24,16,48,18,0,45,19,13,2,6,26,33,51,20,49,29,47,37,25,11]}]
Thus PG(2,2) and PG(2,3) have the source's nonlinear entropy lower bound of respectively 21 and 52 secret entropies over all shares. Their average per-share ratios are respectively 21/14=3/2 and 52/26=2. This is a finite-field example of the same abstract lemma, despite the absence of ordered slopes. It is NOT an asymptotic proof for all q.

A random greedy search at q=5 reached 149 out of 186 flags (not a complete certificate); a version using the safe-pruning rule reached 131 in 400 trials. These are heuristic observations and neither proves nonexistence. The complete q=2,3 witness orders above are exact certificates regardless of the method that found them.

## Topological version and cost comparison
The planar theorem extends verbatim from straight lines to a finite family of continuous graphs y=f_l(x) such that distinct curves intersect at most once, with a specified edge only for true point incidences. At a point, order passing curves by their vertical order immediately to its right: any pair through the point keeps its strict vertical order on the whole right half-line, by continuity and absence of another intersection. At a curve, order its points by decreasing x. Define K as the observed points to the right on or above the curve; all three nested-set conditions follow exactly as for lines. Thus the entropy edge lower bound needs only this order type, not linear equations. For actual pseudoline arrangements satisfying these hypotheses this realizes the source's wedge argument combinatorially.

For the point/line graph, compare against the simple star-cover upper construction from the source. A useful general observation: choosing stars centered at a minimum vertex cover and assigning each edge to one of its cover endpoints uses one independent pad per chosen center and one masked copy per edge. Thus the total share entropy is at most (|E|+τ(G))H(S), where τ is minimum vertex-cover size, regardless of the bipartition chosen for the centers. An unauthorized independent set cannot contain both a pad and its corresponding masked secret; independence of pads gives the usual security. Among decompositions into stars charging one secret per edge and one pad per chosen center, τ is also the exact minimum center cost. This is a mathematical cost bound for the public, defensive graph-based scheme, not a new attack or vulnerability.

## Archive bridges
- [Odd-wedge color and borrow marks](https://github.com/eliottcassidy2000/math/commit/e79756fb0ebc5d8c7da19c64abe6e61269e11759): the revealed region K is a literal nested bitset, whose first forbidden membership is the legal-sweep failure.
- [Chorded Gauss staircase and sevenfold wedge pages](https://github.com/eliottcassidy2000/math/commit/eb08b610c5161c4c71396faf854f9929b1acf3b2): a coordinate wedge and a combinatorial flag order now certify the same entropy budget; PG(2,2)'s seven sites are a concrete discrete bridge.
- [Nonlinear three-slice incidence bound over finite fields](https://github.com/eliottcassidy2000/math/commit/2c406ef908b543b103c3e99d3a416d4bf7bd058b): direct finite-field order certificates supply another route to nonlinear incidence information constraints, without claiming the general projection bound.

This also connects the just-closed max-nine selector theorem to a distinct resource-budget framework: named flags and not merely degree counts control the charge. The full finite-plane asymptotic entropy question and unrestricted Erdős 151 remain open. Scope: graph theorem and its exposition reviewed; remaining superlinear/access-structure proof and Lean files pending.
