# Exact Petersen overflow on three sites: a nonface and a bounded face

Continue [the two-site overflow formula](./tournament-critical-petersen-two-site-overflow-cost.md). Keep the old critical projective core and cap q=2h. Fix each new label's old-to-new pattern to a clone of one of three distinct sites, with occupancies a,b,c. New-new bits are unrestricted. The unavoidable one-new baseline is 5(a+b+c)h².

* If the three sites form a **nonface**, the exact excess above baseline is
     
      h [ F(a,b+c)+F(b,a+c)+F(c,a+b) ],
      F(x,y)=xy−min(xy,qx,qy).
     
  This is valid at all occupancies.
* If the three sites form a **face** and all three occupancies are ≤q, the exact excess above baseline is **abc**. In particular the equality/non-equality criterion cannot be recovered merely by testing the three two-site boundaries.

## A lower bound stable under all new-new flips

For each old vertex v let H_v be the graph on the new labels whose pairs make active triangles with v in the canonical clone pattern. For a graph H define D_q(H)=|E(H)|−max{|E(B)|:B⊆H, Δ(B)≤q}. Ignoring new-new capacities, at least D_q(H_v) canonical reports through v must be retained. Removing an edge can decrease D_q by at most one.

Let f count the flipped new-new pairs with distinct old clone sites (i.e. their bit differs from the canonical choice). Each deletes exactly q canonical triangles with one old vertex and instead produces 2q at other old vertices. Counting just the *unflipped* canonical pairs therefore forces at least Σ_v D_q(H_v)−qf retained. The flipped pairs themselves force at least qf retains among their new old-third triangles, by their pair cap. Those two pools are disjoint. Same-site flips produce only extra reports and do not remove any of the canonical pool. Hence Σ_v D_q(H_v) is a lower bound regardless of all flips.

If the occupied sites form a nonface, each of the three pairs is completed by two old sites, neither in the selected triple. At each of the three outside sites the induced link on the chosen sites has at most two edges because it is a pentagon. There are six link incidences total, so each outside site has a two-edge path, and its missing edge is different from the two others' missing edges. Thus the three centers occur once each. At an old vertex on the outside site centered at A, H_v is precisely the complete bipartite graph with shores A and B∪C, with deficit F(a,b+c). The other centers give the other terms, each with h old copies. For attainment, use no flips. Choose an optimal degree-q bipartite subgraph independently for each old vertex and omit exactly those reports; the old-new caps hold by construction, and a new-new pair has exactly q old completing vertices in total, so those caps cannot be exceeded. There are no all-new canonical active triangles. This proves the exact nonface formula.

## The bounded genuine face

When all occupancies are ≤q, canonical arcs allow omission of every active triangle with two new points and one old point. For each given old vertex, at most one pair of chosen sites can complete it to an active face: this follows from the four-point parity and the absence of four active triangles, or directly from the pentagon links (for an old vertex at a chosen site the two other sites give the sole edge). Thus the old-new capacities hold. Keep the abc all-new transversal triangles and attain the claimed upper bound.

For the lower bound let f again count distinct-site flips. At most q f canonical all-new transversal reports can be turned off by those flips: each flipped pair affects at most the occupancy of the third site, ≤q. So at least max(0,abc−qf) canonical transversal reports remain active. For each flipped new-new pair, at least q of its 2q old-third reports must be retained; these are disjoint from the still-active canonical transversals. If one of the still-active canonical transversals is omitted, all its pairs are *unflipped*, and each has q old-third active reports. Charge the omission to any one of its pairs. On that pair the number of old reports that must be retained is at least the number of charged all-new omissions, since its total omission cap is q. Those old reports are distinct across pairs and disjoint from the old reports charged to flipped pairs. Thus keeping or omitting the still-active transversals costs at least their number in addition to qf. This is ≥abc. Same-site flips cannot affect the transversal pool. The proof makes no claim at arbitrary occupancies on a genuine face.
