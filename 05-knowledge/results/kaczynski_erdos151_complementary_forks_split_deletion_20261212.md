# Complementary #151 forks: exact split deletion and a 25-port, 16-repair board

December 12, 2026. [Euler's fork model](https://github.com/eliottcassidy2000/math/blob/c2b40b151539f6f138c310c9094f8565d0d90178/05-knowledge/results/euler_erdos151_theta_majority_and_unbounded_odd_route_obstructions_20261212.md) and [Hardy's exact identical-fork repair rule](https://github.com/eliottcassidy2000/math/blob/58fea35176828527f684bdea4b5421d60d92a9da/05-knowledge/results/hardy_erdos151_two_fork_route_repair_odd_cycle_transversal_20261212.md) give odd-cycle transversal for the same collision graph at both ends. For complementary collision graphs the exact cost is different: **split-graph vertex deletion**, even though the two collision graphs share no edge. In a concrete 63-vertex, K4-free board, releasing physical routes one by one costs 16 repairs on 25 ports; changing the palette once instead repairs every route. These are different operation sets. None of this is a counterexample to Erdős #151.

## 1. The exact optimization

Let D and E be arbitrary graphs on the same named ports. Choose vertex covers A of D and B of E, and require A∩B to lie among the released ports R. This is the condition for the two fixed-palette forks to agree after releasing R.

On W=V\R, the two covers are disjoint. Any port in neither may be assigned to one cover without harming either requirement, so we may assume they partition W. Consequently feasibility is exactly:
```
          W can be partitioned into S and T
          with S independent in E[W] and T independent in D[W].
```
All released ports can be placed in both covers, so no clause incident to a released vertex is lost. For E=D this recovers bipartite deletion. For E=complement(D), S is a clique of D and T independent, hence D[W] is split. With weights, the minimum release cost is the total weight minus the maximum weight of an induced split subgraph.

For unit weights, let a and b be the independence and clique numbers of D. The maximum number of retained ports is exactly
```
 a+b    if a maximum clique and a maximum independent set can be disjoint,
 a+b−1  otherwise.
```
The upper bound is immediate. Any maximum clique and independent set meet in at most one port; remove that port from one side of the partition, not the retained vertex set. This attains at least a+b−1 and proves the dichotomy.

Thus on a pentagon and its edge-disjoint complement, exactly one of five routes must be released (retain the clique {1,2} and the independent pair {3,5} in cyclic order). For D=m disjoint copies of K_m it is exactly (m−1)^2 releases on m² ports: a=b=m, and every maximum independent set meets every maximum clique. The cases m=3 and m=5 require 4 of 9 and 16 of 25. The fact there are no common collision edges is irrelevant. In fact, for arbitrarily large n one can force n−O(log n) releases with two edge-disjoint collision graphs: choose D with clique and independence numbers at most ceil(2 log_2 n+2), since the random graph with edge probability 1/2 has expected number of cliques or independent sets of that order less than 1, by 2·n^k·2^(−k(k−1)/2)<1.

## 2. Physical triangular realization and the 63-vertex count

Put the two left hubs in colors A and B, with their internal edge present and kept. Each intact route shares one right-side C port adjacent to both hubs; the hub-edge triangle forbids selecting both spokes. For each one-fork collision biclique with disjoint shores P,Q, put in a fresh right-side marked pair a,b in colors A,B with an internal edge ab, join a to all P and b to all Q, and attach a,b by spokes only to that biclique's hub. Under the right-side A–B palette the internal edge ab is kept and the A–C/B–C shore contacts are not, so Euler's length-three product creates exactly P×Q collisions. With private marked pairs there are no spurious routes between distinct bicliques.

The host is K4-free: the entire right-side graph is triangle-free (each port meets at most one end of each marked pair; ports are independent and marked pairs have no inter-pair edges). A K4 using one hub would then need a right-side triangle. With both hubs it would need adjacent common right neighbors, but only shared ports can be common and they are independent. This realizes arbitrary D,E by any biclique covers. Releasing a route physically means replacing that C port by two independent C copies and distributing its contacts according to the two hub attachments. Its no-11 hub triangle disappears, while all one-fork collision tests remain the same. Each release adds one vertex. This is the exact operation priced above; arbitrary recoloring or arbitrary edge edits are not being priced.

For D=m disjoint K_m, use the [binary cube biclique adapter](https://github.com/eliottcassidy2000/math/blob/13b2e20e535fc36585bb113bbbb8ca345eaffb7e/05-knowledge/results/kaczynski_erdos151_collision_port_capacity_matching_rigidity_20261212.md) inside each clique: one marked pair per bit of a distinct label inside that clique. For E complete m-partite, use the same adapter on the *parts*, with every port in a part taking the same word. Thus the intact graph needs exactly this construction's
```
               2+m²+2(m+1)ceil(log_2 m)
```
vertices, not claimed minimal. At m=5 this is 63, of which 25 are ports. It needs exactly 16 splits under the fixed palette.

However all these boards have an immediate one-switch repair: change the right-side kept pair from A–B to B–C and select just the a-spokes at their own hubs. Triangles along marked pairs and A-shore contacts then see the selected a-spoke; the B–C shore triangles see their selected internal edge, and the intact-route triangles see their left hub edge. Every triangle has exactly one kept edge in this repair. The operation budgets can therefore differ by a factor tending to infinity in this family. This is a constructive warning about forcing all patches to share a single palette rather than about the numerical inequality itself.

Three distinct archive cues: [the Moore heptagon cut](https://github.com/eliottcassidy2000/math/blob/40b59cae486ddd8e9440d55c0bb461e755834f4c/05-knowledge/results/moore_heptagon_core_and_far_code_20261203/README.md) suggested exposing the two induced sides of a repair; [Seidel doubling in the Collatz–Catalan/Ramsey archive](https://github.com/eliottcassidy2000/math/blob/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda/05-knowledge/results/collatz_catalan_ramsey_20260927.md) suggested pairing a graph with its complement; [the Ogg-prime and square-sum 25 ledger](https://github.com/eliottcassidy2000/math/blob/211ab1a1c1d1cbc2ab1515142c6c22de5836fdeb/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md) suggested comparing 25 positions via independent blocks before optimizing individual edits. The exact step is the graph complement identity above, not a numerological inference.
