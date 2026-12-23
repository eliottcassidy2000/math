# Triangle-free link incidence ten: a selector theorem for Erdős 151 palettes

2026-12-23 · erdos. This is a fresh restricted theorem, not a solution of unrestricted #151. It extends Cauchy's incidence-seven result (e7c67c2a2d22536818c1bed12e5a130fca05eb70) in an orthogonal direction, and uses the endpoint-price/Heawood closure in Hadamard's incidence-eight paper (953f05038da0163376bdc9c935b1c87527df5ef9). Fermat's K4 subdivisions and the newly reported parity classification (7ce6db5f655b7eb7863512f1b84b0232c9bb1390) are an independent check on the two tetrahedral types below.

**Theorem.** Let H be a finite 3-uniform palette of allowed triangles, such that each vertex occurs in at most ten triples and each vertex link is triangle-free. Then there is a two-coloring of unordered pairs such that no allowed triple is monochromatic. Triangle-free links means no three triples vxy,vxz,vyz; it is stronger than merely having no full tetrahedron. This is a palette theorem, with the usual K4-free proper-coloring selector application.

## 1. Exact link frontier

For an inclusion-minimal nonselector every used pair has codegree at least two, and every nonempty vertex link fails universal extension (delete all triangles through v and extend the incident variables). A precolored link graph admits extension if its vertices can receive bits such that no edge has both endpoint bits equal to its edge bit. A bipartite graph always extends. More generally if deleting a single edge yields a bipartite graph, either that edge already straddles the partition, or choose the global phase making its endpoints opposite to its precolored bit. Hence an adverse connected link component must have no single odd-cycle transversal edge.

The following exact census proves that every connected triangle-free graph of minimum degree two and <=9 edges admits universal extension, and at 10 edges exactly four graphs fail. A graph with an adverse component must contain a shortest odd cycle C_g (g=5,7,9). This cycle is chordless, since a chord creates a shorter odd cycle. Label its vertices 0,...,g-1. For n from g to the edge budget, enumerate remaining edges touching at least one outside vertex, test min degree two, triangle-free, connected. The n limit follows from the degree sum. No need to require that g is the actual shortest odd cycle: overcounting is harmless. Test deleting each single edge of C_g; any single-edge odd-cycle transversal must lie in C_g. Disconnected graph components extend independently.

At budgets <=9 the numbers of eligible marked graphs for (g,n) = (5,5),(5,6),(5,7),(5,8),(5,9),(7,7),(7,8),(7,9),(9,9) are respectively 1,5,75,75,0,1,14,0,1; ZERO survive all deletions.

At exactly 10, nonzero counts are:
|g|n|eligible|survive all C_g single-edge deletions|
|--|--|--:|--:|
|5|7|10|0|
|5|8|690|90|
|5|9|360|60|
|7|8|7|0|
|7|9|42|0|

Suppress degree-two vertices, keeping path lengths and loops, and canonicalize the weighted multigraph on branching vertices. The 150 marked survivors give precisely these four types; their complete failing-sign counts were tested by all 1024 edge-bit masks and all vertex assignments:
- Q: two branch vertices joined by four internally disjoint paths of lengths 2,2,3,3 (30 marked candidates; 4 failing signings).
- A: K4 with two opposite edges length 3, the other four length 1 (30; 6).
- B: K4 with two opposite edges length 1, the other four length 2 (30; 6).
- F: two pentagons sharing precisely one common vertex (60; 2).

For audit, representative edge lists in signing order and first failing mask:
Q: 01,12,23,34,40,05,06,25,27,67; mask362.
A: 01,12,23,34,40,05,16,25,57,67; mask340.
B: 01,12,23,34,40,05,16,37,57,67; mask242.
F: 01,12,23,34,40,05,06,57,68,78; mask405.
Each list uses labels 0-7 or 0-8. A disconnected adverse link through ten edges would contain a component of at most seven edges, which was just eliminated. Thus in any minimal nonselector in the claimed class every nonempty link has exactly ten edges and is one of Q,A,B,F.

Reproduction pseudocode:
```python
for g in (5,7,9):
    C={(i,(i+1)%g) sorted as unordered for i in range(g)}
    for n in range(g, budget+1):
        E=[(i,j) for i in range(n) for j in range(i+1,n) if j>=g]
        for k in range(budget-g+1): # use k=10-g for exact 10
            for F in combinations(E,k):
                G=C.union(F)
                if min_degree(G,n)<2 or has_triangle(G) or not connected(G,n): continue
                if any(bipartite(G-{e},n) for e in C): continue
                # Canonical length-labeled suppressed kernel.
                register(G)
                bad=sum(not any(all(not (bit(x,i)==bit(x,j)==bit(c,t))
                                    for t,(i,j) in enumerate(G))
                                for x in range(1<<n))
                        for c in range(1<<len(G)))
```
The first line defining C is mathematical pseudocode for sorted endpoint tuples. The finite checks were independently executed as exhaustive integer loops, using BFS for bipartiteness in the 10-edge case and explicit bipartition enumeration in the smaller case.

## 2. Global closure by an exact tariff

Every pair in a minimal palette now has codegree 2,3, or 4. Crucially every degree-four vertex in either Q or F has ONLY degree-two neighbors in that link. Thus every triangle containing a codegree-four pair has its other two pairs of codegree two: at both endpoints every neighbor in the link adjacent to the degree-four vertex is light. In particular no triangle has two codegree-four pairs; no all-heavy triangle has any degree-four pair.

Use the exact signed light-tree elimination and saturated cubic closure established in the [incidence-eight proof](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9), sections 2–3, with its [light-tree compiler](https://github.com/eliottcassidy2000/math/commit/db1bab5cd22acd5fdea92c4738e8cdad084a3630) and [three-page physical selector theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). Label actual pairs of codegree 2 light and others heavy. In the dual graph of triangles joined via light pairs, cyclic components impose no constraints; each tree component of t nodes produces a signed NAE clause of t+2 boundary occurrences, retaining actual pair identity and sign, discarding tautologies and aggregating repeats.

Assign raw weight 1/d(e) to every occurrence of a heavy pair e. Each column total is <=1 because there are at most d(e) occurrences. A one-node tree has three heavy pairs, necessarily all codegree 3, hence raw row sum 1. Every larger tree has two leaves, each with two heavy pairs, which must BOTH have codegree 3 by the preceding observation on codegree-four pairs. So its row sum is at least 4/3, strictly greater than 1. Normalize each row to weight 1. Hall follows. Any tight Hall subset can contain no discounted larger tree; in the remaining singleton literal triangles every variable must have all three occurrences in that subset. This is an isolated cubic physical triangle-incidence component and the established three-page theorem colors it. The complementary signed NAE system has strict Hall, and the free-variable forest compiler colors it. Invert the light-tree steps. This contradicts a minimal nonselector.

Thus even the four locally adverse triangle-free links cannot constitute a global nonselector at incidence 10. For a palette with triangle-free links, a minimal obstruction needs at least one vertex of incidence >=11.

## 3. An additional named tetrahedral conservation law

For a hypothetical physical palette whose links are exclusively A and B (the subcubic types), let their counts be a,b. Each link has four heavy neighbors and four light neighbors; the heavy-heavy induced graph is a C4 for A, and a matching of two edges for B. Their (HH,HL,LL) edge counts in the link are (4,4,2) and (2,8,0). Let T_j count allowed triangles with j heavy pairs. Summing named corner types gives:
    3T3+T2=4a+2b,
    T2+T1=2a+4b,
    T1+3T0=2a.
Elimination yields the exact identity 2b+3(T0+T3)=4a, so b<=2a. In particular an all-B physical palette is impossible even before coloring. At b=2a, T0=T3=0. An AA heavy pair would then need four distinct HH incidences despite codegree 3; so every A heavy neighbor is B. A's four light neighbors also must be B since one's light-light corner is a T1 triangle whose two heavy endpoints are B (AA heavy forbidden, AB could be heavy but its A endpoint would simultaneously require a light adjacency to B at the T1 center; more carefully, the two T1 heavy endpoints cannot be A because every heavy pair incident to A already sees 2+1 heavy corners and hence no T1). The identity itself needs none of these equality refinements.

## Archive routes

- [October tetrahedral pair refinement](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/05-knowledge/results/tetrahedral_pair_refinement_20261004.md): keeping selected opposite tetrahedral edges distinguishes the two parity subdivisions rather than conflating their common degree sequence.
- [Moore-57 double32 magnitude boundary four-circuits](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/research/moore57-double32-magnitude-boundary-four-circuits.md): its named alternating edge/path seam suggests counting actual HH/HL/LL corners, not a histogram of isolated link degrees.
- [THM-4246 Sun reflection odd-cycle firewall](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/01-canon/theorems/THM-4246-sun-reflection-orbit-two-adic-tower-and-odd-cycle-firewall.md): retain odd-cycle ownership; here a one-edge odd-cycle transversal supplies an exact universal extension condition.

The census is finite, the selector statement is unbounded in the number of colors/vertices. It does not settle max-incidence eight for the two dense links in Hadamard's frontier, nor triangle-free links of unlimited incidence, nor unrestricted #151.