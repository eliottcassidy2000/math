# 000072 — Ramsey R(3,11): all abelian Cayley candidates and two Exoo local extension basins excluded

Source: [000072](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000072-pke-from-worst-case-equivalence) opening coordinate-permutation motif only. This is independent graph isomorphism and Ramsey construction mathematics.

The preceding [#151 equality-cut theorem](https://github.com/eliottcassidy2000/math/commit/8c1834e6ed5351fcf270419cd0988315b50c5a65) leaves its first possible non-singleton separator k=13, r=11, only if R(3,11)=47 and R(3,12)=59. Constructing a triangle-free 47-vertex graph with independence at most10 would eliminate that branch. We investigated the complete abelian Cayley search and small modifications of the two published 46-vertex constructions. **No improved lower bound was found.** The following are exact finite exclusions, not a claim about unrestricted graphs.

Current literature bounds R(3,11)∈[47,50] are tabulated in [Radziszowski rev18](https://www.cs.rit.edu/~spr/ElJC/sur.pdf), with the two 46-vertex seeds accessible from [Ramsey Graph Repository](https://www.ramseygraphs.org/cell/3/11): [seed1](https://www.ramseygraphs.org/graph/3-11-46-1) (222 edges) and [seed2](https://www.ramseygraphs.org/graph/3-11-46-2) (221 edges). Seed1 is attributed to Exoo's 2013 construction; the second is separately catalogued. Both adjacency matrices were read and independently checked for symmetry, zero diagonal, triangle freeness and independence exactly10.

## All abelian Cayley graphs on 47–49 vertices

A triangle-free graph with alpha≤10 must have maximum degree≤10, since a neighborhood is independent. For an undirected Cayley graph of finite abelian G, its connection set U is inverse-closed, contains no zero, has |U|≤10, and cannot contain a+b=c for any a,b,c∈U. Enumerate each inverse pair once; self-inverse elements cost one rather than two in the degree budget. Every such connection set was generated recursively, rejecting a sum triangle at each insertion. For cyclic groups 47,48,49 quotient by multiplication by units, canonicalizing the bitmask of inverse-pair representatives. For the remaining abelian group types enumerate all connection sets, without quotient. For each retained connection set, test for an independent 11-set containing zero (transitivity makes this exhaustive). Complement clique search uses greedy proper coloring to bound the remaining clique size, followed by recursive branch-and-bound; all successful leaves give actual 11-sets.

Results (cyclic counts by inverse-pair size or degree):
{"ctr":[0,23,230,1173,2898,3059],"classes":[0,1,10,51,126,133],"checked":321,"winner":null,"maxcalls":17,"totalcalls":3537}
[{"n":48,"ctr":{"1":1,"2":22,"3":21,"4":211,"5":182,"6":1048,"7":750,"8":2627,"9":1378,"10":3107},"classes":{"1":1,"2":7,"3":6,"4":40,"5":30,"6":157,"7":103,"8":375,"9":183,"10":437},"checked":1339,"winner":null,"maxcalls":24,"totalcalls":14763},{"n":49,"ctr":{"2":24,"4":252,"6":1365,"8":3654,"10":4305},"classes":{"2":2,"4":12,"6":65,"8":174,"10":205},"checked":458,"winner":null,"maxcalls":12,"totalcalls":5039}]
Noncyclic 49:
{"ctr":{"1":24,"2":252,"3":1344,"4":3402,"5":3528},"winners":[],"total":94070,"maxcalls":13}
Noncyclic 48:
[{"dims":[3,8,2],"ctr":{"1":3,"2":24,"3":61,"4":253,"5":518,"6":1410,"7":2172,"8":4089,"9":4412,"10":5843},"checked":18785,"wins":[],"maxcalls":17,"totalcalls":206746},{"dims":[3,4,4],"ctr":{"1":3,"2":24,"3":57,"4":249,"5":450,"6":1338,"7":1716,"8":3693,"9":3036,"10":5067},"checked":15633,"wins":[],"maxcalls":17,"totalcalls":172099},{"dims":[3,4,2,2],"ctr":{"1":7,"2":40,"3":157,"4":545,"5":1498,"6":3578,"7":7264,"8":12041,"9":17756,"10":20075},"checked":62961,"wins":[],"maxcalls":30,"totalcalls":692872},{"dims":[3,2,2,2,2],"ctr":{"1":15,"2":120,"3":645,"4":2625,"5":8778,"6":24570,"7":55560,"8":107745,"9":166860,"10":212283},"checked":579201,"wins":[],"maxcalls":19,"totalcalls":6371783}]
In total **687,248** representative/actual nonempty connection sets tested, all having an independent 11-set. Empty connections trivial. The abelian group classification gives precisely C47; the five groups of order48 with 2-Sylow partitions 4,31,22,211,1111 and C3; and C49 or C7×C7. Thus no abelian Cayley graph on any eligible order improves the lower bound. This does not classify nonabelian groups or arbitrary vertex-transitive graphs.

Reproduction outline:
```
rec(U, next, degree):
    if U nonempty:
        if cyclic and not canonical under units: skip evaluation
        else: assert clique(complement_Cayley(U), candidates=neighbors_of_0, target=10)
    for later inverse orbit O:
        if degree+|O|<=10 and (U union O) is sum-free:
            rec(U union O, after O, degree+|O|)
```
The clique search chooses characters only of the finite adjacency matrix. A greedy proper coloring assigns each candidate vertex an increasing bound at the stage it is added; branching in reverse and discarding branches with color bound less than remaining target gives an exact existence test.

## Both 46-seed local modification basins: exact certificates

A new vertex may only attach to an independent subset hitting every old independent 10-set. Its degree and every old degree must stay ≤10.

1. Enumerate all maximal independent sets of each seed via maximal-clique Bron–Kerbosch. Counts and full hitting-set census:
[{"g":0,"maximal":16360,"hist":{"8":20,"9":588,"10":15752},"max10":15752,"hitters":0,"example":[]},{"g":1,"maximal":16657,"hist":{"8":31,"9":1357,"10":15269},"max10":15269,"hitters":0,"example":[]}]
No independent set hits every maximum independent set, even before enforcing old degree capacities. Maximal eligible low-degree subsets give the same negative result (19 and34 maximal choices).

2. Adjacent splitting of vertex v into two vertices using subsets of its original neighbors. Every maximum independent 10-set of G−v must meet BOTH new neighborhoods; those neighborhoods must be disjoint (else triangle through the new edge). For every one of 46 vertices in each seed, an explicit independent 10-set meets N(v) in exactly one vertex, certifying failure. Nonadjacent splitting into two vertices with neighborhoods contained in N(v) also fails: in all 92 cases there is an independent9 outside N[v], creating eleven together with the two new sites.
[{"g":0,"tri":false,"oldAlpha10":true,"oldAlpha11":false,"lowDegree":12,"maxSets":19,"min":4,"max":6,"passing":[],"split":{"total":0,"passing":0,"oneWitness":46,"degHist":{"8":4,"9":8,"10":34}}},{"g":1,"tri":false,"oldAlpha10":true,"oldAlpha11":false,"lowDegree":15,"maxSets":34,"min":6,"max":7,"passing":[],"split":{"total":0,"passing":0,"oneWitness":46,"degHist":{"8":3,"9":12,"10":31}}}]
[{"g":0,"nonadjacentSplitPossibleVertices":[],"excluded":46},{"g":1,"nonadjacentSplitPossibleVertices":[],"excluded":46}]

3. Arbitrary edge deletions followed by insertion of a new vertex. An old edge ij is deletion-critical iff its common nonneighbors contain independent9, since the only newly independent sets must contain both endpoints. All critical edges must remain in every valid old-edge deletion subgraph. Exact noncritical lists:
[{"g":0,"crit":217,"safe":[[10,16],[13,30],[13,42],[23,42],[24,29]]},{"g":1,"crit":218,"safe":[[2,13],[15,34],[30,35]]}]
The only possible deletion sets are subsets of those five or three edges, respectively. Test each, retain if alpha≤10, and enumerate maximal independent new neighborhoods on old degree<10 vertices. No candidate is a hitter. All 32+8 deletion subgraphs remain alpha10, but their 1082+452 eligible maximal neighbor sets fail.
[{"g":0,"subsets":32,"valid":32,"totalmax":1082,"win":[]},{"g":1,"subsets":8,"valid":8,"totalmax":452,"win":[]}]

4. Much broader **delete any one vertex, replace with any two**, holding the other 45-vertex induced core fixed. For each deletion w, enumerate every independent subset A of core vertices of degrees below10, |A|≤10. Retain if A intersects every independent10 subset of the core (exactly the old independent10 sets not containing w). Every new vertex must use a retained A. If new vertices are adjacent, both sets must have size≤9 and be disjoint. If not adjacent, overlap is allowed only at old core degree≤8; their union must also hit all independent9 sets. Data:
[{"g":0,"coreCount":46,"candidates":113,"pairsAdj":0,"pairsNonadj":0,"win":[],"maxCandidates":11,"totalSubsets":406806},{"g":1,"coreCount":46,"candidates":81,"pairsAdj":0,"pairsNonadj":0,"win":[],"maxCandidates":8,"totalSubsets":643535}]
Strikingly **there is not even one capacity-compatible pair** of the valid single-extension neighborhoods, before the final independent9 test. Every pair reuses a named degree-nine bottleneck. Thus all 92 replacement cores are excluded, not merely splitting their original deleted neighborhood. These are exact, local proof certificates; global edge additions, simultaneous multi-vertex changes, or entirely new graphs are not excluded.

## Interpretation and next frontier

The first #151 equality-cut gap could still be removed by a non-Cayley 47-vertex construction or a sharper R(3,12) upper bound. The named bottleneck is analogous to the small-shore capacity argument and the first-step graph extension failures under tournament automorphisms. To attempt a constructive lower bound next, use an independent seed at 45 (e.g. new highly symmetric constructions) or change old edges by BOTH insertion and deletion before adding new vertices; simple deletions and replacing one vertex cannot suffice on these two seeds.

Archive connections:
* [Universal twin formula / graph and code extension](https://github.com/eliottcassidy2000/math/commit/b76871135cc678cef65b8966de07b36158880bb2): adjacent versus nonadjacent split characterized by exact hitting and residual independent sets.
* [March derived strongly connected tournaments by inverse Euler transform](https://github.com/eliottcassidy2000/math/commit/5895b5bfa5c041bcbd6a08eaedce02eb926460c0): a whole named family excluded by group structure rather than one board.
* [Spectral moments and independence polynomial](https://github.com/eliottcassidy2000/math/commit/f79918c210f5735f0289b0766ace9f907951db5b): both seeds share the same independence number but differ in maximal-set and extension profiles.
* Riemann's [Ramsey increment equality restriction](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) is the direct proof motivation: raise R(3,11) by a vertex to remove the first exceptional cut.

Session 107/223. Exact structured search exclusions only; R(3,11), #151, and the global construction remain open.
