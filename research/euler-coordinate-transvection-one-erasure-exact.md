# One lost coordinate transvection costs exactly ceil(4d/3)

Fix the basis of F₂^d, d≥3. Each probe tests whether an unknown matrix commutes with I+E_ij, i≠j. With one announced erasure, a fixed bank of distinct coordinate probes forces scalarity from all passing retained tests iff, among banks with fewer than 2(d−1) probes, its directed graph has (i) minimum in- and outdegree at least one, (ii) no arc from a vertex of outdegree one to a vertex of indegree one, and (iii) the undirected multigraph remains connected after deleting any one arc.

Indeed E_ij commutation kills off-diagonal entries in column i and row j, and equates diagonal entries i,j. Thus for the off-diagonal position (a,b) the number of covering tests is outdeg(b)+indeg(a)−1[b→a]; it must be at least two. A zero outdegree at b would force every other vertex to have indegree at least two, and a zero indegree gives the dual statement. Thus (i) is required for any bank with fewer than 2(d−1) tests; more precisely, without that budget restriction the exact general criterion is the displayed covering count together with (iii). Under (i) that count is equivalent to (ii). Disconnected diagonal equality constraints leave nonscalar diagonal matrices, so (iii) is exact.

For a lower bound, suppose m<ceil(4d/3). Then m<2(d−1) for d≥3, so (i) holds. At least 2d−m vertices have outdegree one, and at least 2d−m have indegree one. Their unique outgoing and incoming arcs are disjoint collections by (ii). Thus m≥4d−2m, a contradiction.

For the matching upper bounds, start with hubs and attach leaves by subdividing arcs or by putting a doubled spoke at the hub (one arc in each direction). The short directed cycles described below share hubs; every vertex has positive degrees, every hub has both degrees at least two, and no leaf connects directly to another leaf. The undirected multigraph is connected and every arc lies on a directed cycle, so deleting one arc cannot disconnect it.

* d=3g: take g hubs on a directed cycle with every arc subdivided once, and put one doubled spoke at each hub. For g=1 the subdivision of the hub loop is just a doubled spoke with its own new leaf. This uses 4g probes.
* d=3g+1: add one more doubled spoke to that construction, using 4g+2 probes.
* d=3g+2 (g≥1): take g+1 hubs with a subdivided directed cycle. At two consecutive hubs A,B reserve the spokes; put a doubled spoke at each of the other g−1 hubs. Add a second subdivided A→B path (with a new leaf) and the single arc B→A. Then both reserved hubs have both degrees at least two. This uses 4g+3 probes.

Hence the sharp count is ceil(4d/3) for a coordinate bank subject to one erasure. This does not establish the same count for transvections in arbitrary changing bases, nor for noisy incorrect bits.
