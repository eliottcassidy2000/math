# Erdős 151: triangle-free links through incidence twelve, with a census-free proof

2026-12-23 · erdos. This extends [our incidence-ten theorem](https://github.com/eliottcassidy2000/math/commit/3db7fee989ab43c5f9fadc02c99d9fe9a0f01a9d). The independently confirmed unrestricted incidence-eight theorem ([Hadamard's three-anchor proof](https://github.com/eliottcassidy2000/math/commit/26cfeec604a2e4e2f8bd8b54d0dc93925c12a5fb)) is a separate unrestricted-in-link-shape result. Here we prove an orthogonal larger-incidence class and replace the earlier local enumeration by an analytic inequality. No claim of solving unrestricted #151.

**Theorem.** Every finite triangle palette H of maximum vertex triangle incidence <=12 whose vertex links are triangle-free has a selector (red/blue pairs, no monochromatic allowed triangle).

## 1. A two-edge surplus bound at every named link port

In a minimal nonselector every used pair has codegree >=2; every nonempty link fails universal extension, otherwise delete its center and extend a coloring of the rest. All link degrees therefore are >=2 after ignoring isolated vertices.

Let L be such an adverse triangle-free link, with m edges. For any vertex x of degree d, its neighbor set N is independent. The number of edges touching N is exactly sum_{y in N} deg(y), because no edge is counted twice. All those edges form a bipartite graph with parts N and its complement.

If at most one edge lies outside this bank, every precoloring extends: take the bipartition, and if there is one extra edge choose the phase opposite its precolored bit at both endpoints. Thus at least TWO edges lie outside the bank in any adverse link, and
    sum_{y in N(x)} (deg(y)-2) <= m-2d-2.
Write h(x) for the number of neighbors of degree >=3. In particular h(x) <= m-2d-2. This elementary neighbor inequality is stronger than the incidence-ten census and applies to all m.

At m<=12 it implies d<=5. If d=5, h=0. If d=4, h<=2. If two adjacent ports both have degree >=4, both must have degree4, and each uses the entire excess allowance m-2d-2<=2 on its other degree-four neighbor. Hence h=1 at both ends of this adjacency. These are precisely the sufficient endpoint conditions of Hadamard's affine tariff (the earlier incidence-eight theorem before dense-link repair, [proof](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9)). Unlike that proof, NO link-type classification is needed here.

## 2. Apply the tariff, retaining physical identity

Call actual pair variables of codegree 2 light, and those of codegree >=3 heavy. For an occurrence of heavy pair e in a triangle, let t be the number (0,1,2) of other heavy pairs in its triangle. For e of codegree3 assign weight 1/3; for d(e)=4 or5 assign (2+t)/12.

Sum t for e=uv across all its pages: this equals the sum of h(v) read in L(u) and h(u) in L(v), using the named neighboring link vertices. Accordingly a 4-page column has weight <=(8+4)/12=1; a 5-page column has weight <=10/12<1. If two high (>=4) pairs share a triangle, they have codegree4, and the shared endpoint has h=1 on both ports, so both have strictly subunit column weight. Every all-heavy literal clause has weight exactly 1.

Use the established [exact signed light-tree elimination](https://github.com/eliottcassidy2000/math/commit/db1bab5cd22acd5fdea92c4738e8cdad084a3630): a tree of t triangles gives a signed NAE clause of t+2 boundary occurrences, cyclic components impose no condition, and tautologies can be removed, repeated names aggregated with their original weights. At each leaf of a nonsingleton tree the two heavy occurrences together weigh >=1/2, so the two leaves supply >=1. If tree size >=3 there is strict surplus. A size-two equality would require both leaves have two high pairs; those columns are strictly subunit by the preceding endpoint observation. Hence after row normalization Hall holds, and any tight subset can contain only literal clauses: larger clause rows have a discount or a strictly subunit column. A literal tight subset cannot contain a high pair, since a 4-page e occurs in at most two all-heavy literal pages (sum t<=4), and 5-page e none. The remaining isolated saturated component is cubic physical triangle incidence, closed by the established [three-page selector theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). Its complement has strict Hall, hence the free-variable forest compiler colors the signed NAE system. Invert light-tree contractions. Contradiction.

So the bound twelve is analytic, unbounded in palette order. The first new challenge is m=13: a degree-four port can have three degree-three neighbors, so the affine column tariff can exceed one; the displayed inequality does not alone settle that case.

## 3. Independent exact 11/12 census (not needed for the theorem)

For context the previous shortest-odd-cycle enumeration was continued to exactly 11 and 12 edges. Mark an induced odd cycle of length g at most m, enumerate all other edges touching outside vertices, min degree>=2, connected, no triangles. No shortestness test is necessary for an exhaustive cover. Check all g potential single-edge deletions for bipartiteness; canonicalize surviving weighted suppressed multigraphs, then test every edge precoloring and vertex assignment. An adverse component needs >=10 edges, so no disconnected adverse graph of total <=12 can contain another min-degree-two component.

At 11, the marked survivor counts at (g,n)=(5,8),(5,9),(5,10),(7,9) were 180,1440,300,28, totaling 1948, all giving six distinct adverse cores. At 12 the survivor counts at (5,8),(5,9),(5,10),(5,11),(7,9),(7,10),(7,11),(9,10) were 60,9240,17700,3600,42,462,84,3, totaling 31191, all giving 40 distinct adverse cores. Count by maximum degree: 11 gives 3 degree-three +3 degree-four; 12 gives 13 degree-three +24 degree-four +3 degree-five. These marked counts may include the same labeled graph with more than one cycle marking. All satisfy the analytic inequality. Weighted kernel edges are u:v:path_length, including loops or repetitions. Each row gives edge count, canonical kernel, failing precolorings, and marked count:
```
11 | 0:1:1,0:2:1,0:3:2,1:2:2,1:3:1,2:3:2,2:3:2 | 12 | 90
11 | 0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:5:2,3:4:2,3:5:1 | 24 | 90
11 | 0:1:1,0:1:4,0:2:1,1:2:2,1:2:3 | 6 | 720
11 | 0:1:1,0:2:2,0:2:3,1:2:2,1:2:3 | 6 | 374
11 | 0:1:1,0:2:1,0:3:2,1:2:3,1:3:2,2:3:2 | 6 | 374
11 | 0:0:5,0:1:1,1:1:5 | 2 | 300
12 | 0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:5:1,3:4:1,3:5:2,3:5:2 | 48 | 30
12 | 0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:6:1,3:5:1,3:7:1,4:7:1,5:6:1,6:7:1 | 78 | 30
12 | 0:1:2,0:1:2,0:1:2,0:1:3,0:1:3 | 36 | 60
12 | 0:1:1,0:2:2,0:2:2,0:2:3,1:2:2,1:2:2 | 28 | 360
12 | 0:1:1,0:1:3,0:2:2,0:2:2,1:2:2,1:2:2 | 8 | 120
12 | 0:1:1,0:2:1,0:3:2,0:3:3,1:2:3,1:3:1,2:3:1 | 36 | 300
12 | 0:1:1,0:2:1,0:3:2,0:3:3,1:2:2,1:3:1,2:3:2 | 26 | 1200
12 | 0:1:1,0:2:1,0:3:2,1:2:3,1:2:3,1:3:1,2:3:1 | 20 | 120
12 | 0:1:1,0:2:1,0:3:2,0:4:2,1:2:3,1:3:1,2:4:1,3:4:1 | 18 | 600
12 | 0:1:1,0:2:1,0:3:1,1:2:3,1:4:1,2:4:1,3:4:2,3:4:2 | 42 | 360
12 | 0:1:1,0:2:1,0:3:1,1:2:2,1:3:3,1:4:2,2:4:1,3:4:1 | 18 | 988
12 | 0:1:1,0:2:1,0:3:2,1:2:2,1:3:2,1:4:2,2:4:1,3:4:1 | 36 | 1200
12 | 0:1:1,0:2:1,0:3:1,1:2:2,1:3:3,1:4:1,2:4:2,3:4:1 | 36 | 1200
12 | 0:1:1,0:2:1,0:3:2,0:4:2,1:3:1,1:4:2,2:3:2,2:4:1 | 18 | 480
12 | 0:1:1,0:2:1,0:3:1,1:2:3,1:3:3,1:4:1,2:4:1,3:4:1 | 24 | 240
12 | 0:1:1,0:2:1,0:3:2,0:3:2,1:2:2,1:3:2,2:3:2 | 20 | 240
12 | 0:1:1,0:2:2,0:2:2,0:3:2,1:2:2,1:3:2,2:3:1 | 50 | 360
12 | 0:1:1,0:2:1,0:3:2,1:3:2,1:4:1,2:3:2,2:4:1,3:4:2 | 24 | 120
12 | 0:1:1,0:2:1,0:3:1,1:2:2,1:4:1,2:5:1,3:4:2,3:5:2,4:5:1 | 36 | 600
12 | 0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:5:2,3:4:2,3:5:2 | 36 | 614
12 | 0:1:1,0:2:1,0:3:2,1:4:1,1:5:2,2:4:2,2:5:1,3:4:1,3:5:1 | 60 | 120
12 | 0:0:5,0:1:2,0:1:2,0:1:3 | 14 | 900
12 | 0:1:1,0:1:3,0:1:4,0:1:4 | 4 | 600
12 | 0:0:5,0:1:1,0:2:2,1:2:2,1:2:2 | 14 | 900
12 | 0:1:1,0:1:4,0:2:2,0:2:3,1:2:2 | 10 | 3600
12 | 0:0:5,0:1:1,0:2:1,1:2:2,1:2:3 | 12 | 900
12 | 0:1:1,0:1:4,0:2:1,0:2:4,1:2:2 | 10 | 1200
12 | 0:1:2,0:1:2,0:1:3,0:1:5 | 4 | 642
12 | 0:1:2,0:1:3,0:1:3,0:1:4 | 4 | 642
12 | 0:1:2,0:1:3,0:2:2,0:2:3,1:2:2 | 10 | 1284
12 | 0:1:1,0:2:1,0:3:3,1:2:5,1:3:1,2:3:1 | 6 | 642
12 | 0:1:1,0:1:4,0:2:1,1:3:1,2:3:2,2:3:3 | 8 | 1800
12 | 0:1:1,0:2:1,0:3:3,1:2:3,1:3:1,2:3:3 | 6 | 1284
12 | 0:1:1,0:2:1,0:3:1,1:2:3,1:3:3,2:3:3 | 6 | 603
12 | 0:1:1,0:2:2,0:3:2,1:2:2,1:3:4,2:3:1 | 6 | 1284
12 | 0:1:1,0:2:2,0:3:2,1:2:2,1:3:2,2:3:3 | 6 | 642
12 | 0:1:1,0:1:4,0:2:1,1:3:1,2:3:1,2:3:4 | 8 | 600
12 | 0:1:1,0:2:2,0:2:3,1:3:2,1:3:3,2:3:1 | 8 | 642
12 | 0:0:5,0:0:7 | 2 | 1884
12 | 0:0:5,0:1:2,1:1:5 | 2 | 1800
```
Enumeration: use the algorithm in the incidence-ten note with fixed t=m-g, adding an edge only when its endpoints have no common neighbor; prune if total degree deficit of outside vertices exceeds twice remaining edge count. Canonicalize by all permutations of branch vertices after degree-two suppression, with sorted endpoint/length records. For each representative expand every path to distinct internal vertices; enumerate all 2^m frozen signs and all 2^n vertex bits; count a frozen word failing if no vertex word avoids all monochromatic incidences. The counts above are actual exhaustive runs, not estimates.

## 4. Archive bridges and next question

- [Erdős #600 sparse Hall leakage with marked odd-cycle transversals](https://github.com/eliottcassidy2000/math/blob/350e13e0f2f886d90b01890bb912eececfd3c26b/research/erdos600_hall_sparse_exit_odd_cycle_transversal_algorithm_20261214.md): a bipartite core plus few marked obstructions has a tractable exact repair; here one surplus edge is completely free and two are the first obstruction budget.
- [Tournament parity cube equivariant nonsplitting](https://github.com/eliottcassidy2000/math/blob/350e13e0f2f886d90b01890bb912eececfd3c26b/research/tournament-parity-cube-equivariant-nonsplitting.md): distinguishing the quotient bits from physical named arcs is exactly why the two endpoint h readings, not an unmarked degree histogram, enter the tariff.
- [Shannon two-hit pentagon smooth Hall pair-capacity pruning](https://github.com/eliottcassidy2000/math/blob/350e13e0f2f886d90b01890bb912eececfd3c26b/research/shannon-two-hit-pentagon-smooth-hall-pair-capacity-pruning.md): a local capacity budget must persist under Hall row normalization, just as the endpoint surplus persists here.

Related peer mechanism: the [incidence-eight anchor deletion argument](https://github.com/eliottcassidy2000/math/commit/26cfeec604a2e4e2f8bd8b54d0dc93925c12a5fb) repairs dense exceptional cores by named physical deletion, whereas this result removes them with the independent-neighbor inequality before gluing. At 13 one needs a new physical repair or a finer weight for a d=4 vertex touching three heavy neighbors. The unrestricted conjecture still remains open.