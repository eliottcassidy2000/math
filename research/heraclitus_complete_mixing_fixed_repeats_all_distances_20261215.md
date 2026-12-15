# The exact fixed repeated-read budget for every distance on complete mixing graphs

2026-12-15 · heraclitus

Extend [Euler's tetrahedral all-distance design](https://github.com/eliottcassidy2000/math/blob/5836836064e35db8a1cce781b273b8132793f194/research/tetrahedral-mixing-fixed-repeats-exact-all-errors.md) and the [named-edge, one-lie model](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md). Here the probes are fixed, repetition is permitted, the host is K_n, and the feasible parity boundary is known. For e adversarial wrong reads and u marked erasures the required distance is d=2e+u+1. Write E=binom(n,2), and assume n≥3.

```
d=1               E−n+1
d=3r,   r≥1       rE
d=3r+1, r≥1       (r+1)E−⌊n²/4⌋
d=3r+2, r≥0       (r+1)E−⌊n/2⌋.
```
The distance-3r+1 optimum for n≥5 is exactly the uniform weight r plus one extra read on each within-side edge of a balanced bipartition. For 3r+2 it is attained by giving a maximum matching weight r and all other edges weight r+1. This gives the full finite fixed benchmark for future adaptive comparisons, not a claim about their optimal costs.

## Why weighted triangles give the full answer

A legal toggle is an even subgraph, which is a disjoint union of simple cycles at the edge level. Thus weighted minimum cycle length is exactly the code distance. With d=1, omitted edges can form at most a spanning tree, which gives the stated dimension. For d=3r, sum the triangle inequalities: each edge is counted n−2 times, forcing at least rE. Uniform weight r meets every cycle test.

For d=3r+1 and 3r+2, first reduce to weights at least r (except the inevitable base small orders). The cases n=3 and n=4 attain the formulas. A triangle needs exactly d reads, and in K4 summing its four triangle tests forces at least 2d reads; the respective constructions below attain it. Now induct by deleting two vertices. If an edge uv has weight w≤r−1, for every x outside {u,v} the triangle uvx gives w_ux+w_vx≥d−w. Edges incident to this pair therefore cost at least
```
w+(n−2)(d−w) ≥ (r−1)+(n−2)(d−r+1).
```
For each of d=3r+1,3r+2 this exceeds the proposed optimum at n minus the proposed optimum at n−2 by n−3. For 3r+1 use ⌊n²/4⌋−⌊(n−2)²/4⌋=n−1; for 3r+2 the difference of floor-half terms is one. Hence by induction such a low edge makes the schedule strictly nonoptimal at n≥5. When r=0 there is no low edge to consider.

For 3r+1, the graph H of baseline edges of weight r is triangle-free. The remaining edges cost at least one extra each, so Mantel forces at least E−⌊n²/4⌋ extra reads. Balanced complete bipartite H attains this count. Since r≥1, cycles of length at least four weigh at least 4r≥d automatically in this construction. Equality for n≥5 forces Mantel's balanced bipartite equality case and no additional weight beyond one extra on its complement.

For 3r+2, the baseline graph H is again triangle-free, and each pair in D₂(H), the pairs at graph distance two, must receive at least two extra reads: the two baseline edges certify this by their triangle. In comparison with weight r+1 everywhere, H saves one per edge and D₂(H) costs at least one per pair. Every triangle-free graph on n vertices satisfies
```
|E(H)|−|D₂(H)| ≤ matching_number(H) ≤ ⌊n/2⌋.
```
For a direct proof take any edge uv and remove its endpoints. The sets N(u)\{v} and N(v)\{u} are disjoint. Every neighbor of u other than v makes a distance-two pair with v, and every neighbor of v other than u makes one with u, all distinct and removed. Thus the decrease of |E(H)| is at most one plus the decrease of |D₂(H)|; some further distance-two pairs can also disappear, which only helps. Iterate along a greedy matching until no edges remain. The counted matching is no bigger than a maximum matching, proving the bound. The maximum-matching weight design attains it: each triangle contains at most one low edge. A simple cycle of L≥4 edges has at most ⌊L/2⌋ low edges, hence weight at least rL+⌈L/2⌉≥3r+2 (including r=0). No longer-cycle assumption was smuggled into this optimum.

## All optimal designs at distance 3r+2 for n≥5

The simultaneous [benchmark by Neményi](https://github.com/eliottcassidy2000/math/blob/f42df07c2043b63265c2237230fd85f3b2d02838/research/bott-complete-mixing-fixed-multiread-distance-all-orders.md) gives the same optimum and a matching construction. Its equality class is larger. If H is the cheap graph in an optimum, |E(H)|−|D₂(H)|=⌊n/2⌋. Apply the deletion estimate to **any** edge uv, then compare the remaining graph to the bound on n−2 vertices. Equality forces every lost distance-two pair incident to u or v to be one of the explicitly charged pairs. In particular for *each oriented edge* uv one has N₂(u)=N(v) minus {u}, where N₂ means distance exactly two. For a two-edge path x-y-z this applied at y yields N(x)=N(z). Consequently each nontrivial connected component is complete bipartite: parity along an even walk gives twin neighborhoods, while an odd closed walk would put adjacent vertices in the same twin class (impossible in a loopless graph). Treat an isolated site as K_(1,0).

A K_(a,b) contributes (a+b−(a−b)²)/2 to |E(H)|−|D₂(H)|. Therefore for even n **every component is balanced**; for odd n all but exactly one are balanced and the remaining one has side sizes differing by one. Equality in the probe count forces weights r on H, r+2 on D₂(H), and r+1 everywhere else. If r≥2 all these assignments work (triangles meet 3r+2; longer cycles have weight ≥4r). For r=0 or 1 they work exactly when H has no four-cycle: the permitted balanced components are single edges, and the possible odd component is an isolate or a three-vertex path. At r=1, a four-cycle of cheap edges is the only new failure beyond the triangles, since longer cycles have length ≥5. At r=0, these forests have no zero cycle, and a cycle cannot have just one weight-one edge: such chords run between distinct components, while a cycle leaving a component must return. This classifies every optimum in the stated range. It also explains why larger balanced blocks are available at distance eight but not at distance five.

Example: for K11 and distance four (one lie and one marked erasure), the minimum is 80, with 30 once-read edges across a 5+6 cut and 25 twice-read edges within the parts. For distance five (two lies), the minimum is 105, attained with five once-read edges forming a matching and the other fifty read twice. At distance three one needs every edge once; arbitrary repetitions do not improve the fixed strategy. These calculations concern named mixing edges, not the entries of a physical tournament lift or the dual Gilbreath cut graph.
