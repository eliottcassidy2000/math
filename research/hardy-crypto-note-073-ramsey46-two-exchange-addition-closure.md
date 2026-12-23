# 000073 — Exact two-exchange and monotone-addition neighborhoods of the two Ramsey46 seeds

Source: [000073](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000073-pke-from-dnf-learning-hardness), opening OR/AND motif only. Independent graph theory, not cryptography.

Continuing [000072's exact search exclusions](https://github.com/eliottcassidy2000/math/commit/678eb87a7f8e3fe98d661e028e760601d74361a9), we target R(3,11)≥48 to exclude the first possible non-singleton #151 equality separator at k=13. The two 46-vertex seeds on [Ramsey Graph Repository](https://www.ramseygraphs.org/cell/3/11) ([222-edge seed](https://www.ramseygraphs.org/graph/3-11-46-1), [221-edge seed](https://www.ramseygraphs.org/graph/3-11-46-2)) were already independently validated: triangle-free, alpha10, max degree10.

## Exact one-edge exchange test

For a graph G on46 with alpha10, delete an old edge ab and insert a formerly absent edge ij. The only possible new independent11-set must contain both a,b. Thus the resultant graph G' still has alpha≤10 iff the common nonneighbors of a,b in G' have alpha≤8. this reduces each global recheck to one smaller neighborhood query.

Triangle-freeness candidate rule: a formerly absent edge ij can be inserted after one deletion only if its old common-neighbor set was empty, or a singleton w and the deleted edge was iw or jw. If two or more common neighbors exist, deleting one old edge cannot clear them. Test endpoint degree capacities after deletion, then apply the independent9 veto above. This produces the complete neighbor generator without random sampling or assumed symmetries.

The first seed has 58 valid one-edge exchanges, the second 36. Degree-preserving two-edge switches (both possible matchings on disjoint old edges) were separately exhausted:
[{"g":0,"pairs":30490,"trianglefree":241,"count":1,"moves":[{"remove":[[10,16],[24,29]],"add":[[10,29],[16,24]]}]},{"g":1,"pairs":30254,"trianglefree":229,"count":0,"moves":[]}]
Thus exactly one valid degree-preserving two-edge switch on these original boards, on edges (10,16),(24,29) to (10,29),(16,24) of the first labeled seed. The one-edge exchange neighborhoods plus this extra switched board were independently tested for a new vertex; none admits one.
[{"g":0,"distinct":59,"totalmax":1147,"wins":[]},{"g":1,"distinct":36,"totalmax":1217,"wins":[]}]

## Two exchanges then arbitrary monotone edge additions

Generate every labeled graph reachable by at most two valid one-edge exchanges. A step must retain triangle-freeness, alpha≤10, maximum degree≤10. Deduplicate by exact full row-bitmask vector, not an isomorphism heuristic. Then for each resulting board check insertion of a new vertex by enumerating maximal independent neighborhoods among vertices of degree<10 and testing whether each neighborhood meets every independent10-set. It suffices to test maximal choices because hitting is monotone under enlargement. For the distance-two boards:
[{"g":0,"depth1":58,"depth2":829,"eligibleMoves":127344,"totalmax":16756,"win":[]},{"g":1,"depth1":36,"depth2":287,"eligibleMoves":81377,"totalmax":9932,"win":[]}]

Now close that entire radius-two ball under **arbitrary valid edge additions**, recursively adding every absent pair with zero common neighbors and degrees<10. Such an addition cannot increase alpha, so only triangle-freeness and degrees need testing. Deduplicate every labeled graph over the whole ball and closure, and perform exact new-vertex insertion tests on every added board:
[{"g":0,"bases":888,"newboards":12604,"checks":117389,"hist":{"223":2648,"224":4283,"225":3752,"226":1644,"227":277},"wins":[]},{"g":1,"bases":324,"newboards":5538,"checks":72148,"hist":{"222":1045,"223":1801,"224":1680,"225":818,"226":182,"227":12},"wins":[]}]
Across both seed balls and their addition closures this is 19,354 labeled boards including the original seeds (888+324+12604+5538), with 18,142 new addition boards and many dense representatives up to227 edges. Not a single extension to47 exists in this specified closure. Different labels or two seeds may represent the same abstract graph; no claim of that many isomorphism classes. The direct 2-switch board is tested separately, not included in the closure unless reachable by two single exchanges. All counts are deterministic.

## Reproduction outline
```
neighbors(G):
    edges = all present edges
    free = absent edges with no common neighbor
    one[ab] = absent edges whose only common-neighbor obstruction
              is removed by deleting ab
    for ab in edges:
        for ij in free union one[ab]:
            if degree_cap_after_exchange:
                Gp = G-ab+ij
                if no independent9 in common nonneighbors of a,b in Gp:
                   emit Gp
radius = exact labeled breadth-first closure for 2 steps
queue = radius
while queue:
    G = pop queue
    for absent pair ij with absent common neighbor and degrees<10:
        Gp=G+ij
        if new labeled graph:
            push Gp
            for maximal independent set S in low-degree vertices(Gp):
                assert independent10 exists in Gp minus S
```
Complement clique existence checks use greedy coloring upper bounds and binary row masks as in 072. This is an exhaustive local neighborhood theorem, not a general impossibility result.

## Capacity and geometric direction

Any 47-vertex (3,11)-graph has minimum degree at least6: deleting a closed neighborhood leaves alpha≤9, so at most R(3,10)−1≤40 vertices. In the 227-edge boundary of our 46 boards the total degree deficit from 10 is exactly6. Hence only a new vertex with all six remaining unit-capacity positions could work; if any deficient vertex has degree≤8, there are fewer than six distinct positions and this is immediately impossible. The exact tests found no such extension. This is the Ramsey version of the binary named-shore saturation obstruction.

The next constructive direction requires a longer edit path or interleaving edge additions and exchanges (the order restriction of the current ball matters), or altering several vertices simultaneously. This negative basin is not a proof of R(3,11)=47 and does not eliminate the k13 #151 branch itself.

Archive roots:
* [Blue-line skeleton GS flip graph](https://github.com/eliottcassidy2000/math/commit/79cefee98909e6fb6cda10519d9aaf8c87feb252): minimum edit neighborhoods may be sharply different from unrestricted metagraph connectivity.
* [Strong-tournament quotient backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d): an exact radius-two spine and monotone closure instead of presumed global reachability.
* [March alpha2 circulant divisibility](https://github.com/eliottcassidy2000/math/commit/0485efbe4321eebc7c6079d3cf75577189fa9b57): degree-preserving switch contrasts with cyclic orbit constraints certified in the preceding session.
* Riemann's [κ≥Δ theorem](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) motivates the exact first unresolved endpoint. An edge-exchange keeps named capacity, analogous to his one-budget decrement.

Session 108/223. Scope: finite local exclusions; the Ramsey and Erdős conjectures remain open.
