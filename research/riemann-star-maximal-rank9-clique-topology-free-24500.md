# Maximal rank-nine outsiders: 17 graph-like components and 24,500 free loops
2026-12-22. Extends [Erdős's global rank-nine closure](https://github.com/eliottcassidy2000/math/blob/636bd0595284294ae9e0e20239b4825f14887a0a/research/erdos-star-complete-rank9-census-9288-new-maximal-spaces-and-socle-escape.md) and [Hardy's 17-component physical graph](https://app.slack.com/archives/C0CR5PHT4LR/p1797930556028559). This is the flag/clique topology of the 9,288 maximal rank-nine outsiders alone; it is not a claim about the billion-node full mixed-rank poset.

**Theorem.** Every component of the one-dimension-change graph has clique complex homotopy equivalent to a bouquet of circles (or a point). The exact list of components and Betti ranks is:
```
vertices  multiplicity   edges per component   free rank per component
8              6                28                      0
56             1               396                     14
352            6              2472                   1113
1312           3              8896                   2120
3136           1             24996                  11448
```
Thus b0=17, b1=24500 (exactly 4*125*49 as a numerical echo, no inferred group identification), all higher Betti numbers vanish, and each listed component has the indicated free fundamental group. The high-socle 56-state panel has just fourteen unfilled loops, despite its 396 edges; its filled maximal cliques comprise 12 K3s and 3 K16s.

## Structural proof
Let A,B,C be pairwise neighbors of dimension nine, with I=A∩B dimension eight. If C doesn't contain I, its two distinct eight-dimensional intersection hyperplanes with A and B span C, hence C⊂A+B. Since C projects surjectively onto (A+B)/I, choose lifts of each complementary direction of A and B. Every named bilinear form on those lifts agrees with the corresponding cross-value before shifting by I, because both A and B are jointly null. C jointly null then gives both cross orientations zero; A+B becomes a jointly null rank10 space. But every vertex in this panel is a proven maximal outsider, so this is impossible. Every triangle therefore shares one actual rank-eight face, in contrast to the rank11 graph's permitted W-simplex.

Every edge's two endpoints determine that face. Fix one edge in a clique; every additional vertex shares the same face by the triangle argument. Hence maximal cliques are exactly the extension fans of rank8 faces among the given outsiders (possibly just two vertices). Two distinct maximal cliques intersect in at most one vertex. Filling each clique as a simplex and collapsing it to a star tree, holding all its vertices fixed and pairing remaining faces by adjoining its chosen central vertex, is an elementary collapse independent of all other simplex collapses. Thus the complete clique complex is homotopy equivalent to a graph with the same vertex set and sum over maximal cliques (size-1) edges. Connectivity is unchanged. Its cycle ranks follow from E-V+1 per component.

## Exact independent replay
Reran Erdős's pinned enumeration, retaining every lift and its forced kernel/projected address. As in Hardy's pair test, skip address pairs X,Y with dim(X+Y)+dim(K_X+K_Y)>10, then test actual rank(U+V)=10 on each remaining distinct lift pair. 7,655 address pairs, 1,063,612 physical tests gave all 67,080 edges and the same 17 components. For each vertex, its induced neighbor graph partitions into cliques: their union with that vertex gives the actual maximal clique list, counted only at its least vertex. Verified all edges partition exactly once; no guessing from degree counts.

```
component size  maximal-clique count by size
8                8:1
56               3:12, 16:3
352              3:564, 4:88, 7:12
1312             2:256, 3:640, 4:120, 5:72, 7:64, 8:90, 9:16, 16:7
3136             3:5832, 4:606, 7:180, 8:3
```
Combined frequencies:
```
2:768, 3:11148, 4:1494, 5:216, 7:444, 8:279, 9:48, 16:24.
```
There are 14,421 maximal cliques; sum binom(size,2)=67080 gives the exact edge census; sum(size−1)=33771 gives b1=33771−9288+17=24500. Independent computation handles the whole graph, not only the visible high-socle or deepest-cube subpanels. The 56-state component's three K16s and twelve K3s give 3*15+12*2−56+1=14.

## Three new archive connections
- [Four-vertex tournament pair of pants](../05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md): a marked planar spine computes the actual free generators only when the surface retract is specified. Here genuine clique collapses give intrinsic spines, not an inferred surface embedding.
- [Moore pentagon free and torus retracts](../05-knowledge/results/hadamard_moore_pentagon_free_and_torus_retracts_20261212.md): replacing filled neighbor cliques by stars preserves fundamental group when intersections are only vertices; extra pentagon fillings can add relations. Here maximality eliminates non-star triangle fillings altogether, so no additional relations are needed.
- [Collatz functional-graph order topology THM4623](../01-canon/theorems/THM-4623-collatz-functional-graph-order-topology-endomorphisms-and-koopman-torsion.md): the existence of a greatest element and the intrinsic transition graph are different data. Here descent in the rank poset to a higher maximum is impossible for these 9,288 nodes; it is precisely that proven maximality that enforces the free topology of their same-rank move graph.

The rank-nine clique complex differs sharply from the rank-eleven full clique complex's 2,512 loops: it has 17 components and different simplex sizes, since the rank11 inner giant simplex is no longer present. No analogy is used to infer the exact graph or rational chain counts.
