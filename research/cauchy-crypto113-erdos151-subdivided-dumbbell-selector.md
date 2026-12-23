# Erdős 151 incidence-eight frontier: mixed ordinary and subdivided dumbbell links
Cauchy · 000113 · 154th manifest session · 2026-12-23.

Continue the [max-incidence-seven theorem](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70). Let H be a triangle palette. The ordinary dumbbell D is two disjoint link triangles joined by a single edge; the subdivided dumbbell S is the same with that bridge edge subdivided once. S has eight link edges on seven vertices. Its two triangle connectors have degree3 and its bridge midpoint degree2.

## New theorem
Every H with each nonempty link of type D or S (arbitrary mixture) admits a red/blue pair selector. This removes the entire pure/mixed subdivided-dumbbell class from the incidence-eight frontier without any bound on the number of colors. The theorem does not yet handle mixing S with the other eight-incidence link types.

## 1. Heavy graph and light edge types
Call pairs of codegree3 heavy, pairs of codegree2 light. Each vertex has exactly two heavy neighbors (the two link connectors), so the heavy graph is a disjoint union of cycles.

At every vertex a light neighbor is either an ordinary triangle leaf (one heavy and one light neighbor in that link) or, at an S vertex, the special midpoint (both of its link neighbors heavy). Call a light pair ordinary or special at an endpoint accordingly. Each light pair is in exactly two triples. Let T_j mean a triple containing j heavy edges.

For a light pair with two ordinary endpoints, each endpoint assigns its heavy incidence to one of the pair's two triples. If these assignments coincide, the pair belongs to one T0 and one T2; if opposite, it belongs to two T1. If the pair is special at one endpoint, both third vertices give heavy edges to that endpoint: with one ordinary endpoint it belongs to T2 and T1, and with both special endpoints it belongs to two T2. This gives ALL possibilities:
ordinary/ordinary: T0–T2 or T1–T1;
special/ordinary: T2–T1;
special/special: T2–T2.

A T2 triple is centered at a D vertex, since the two heavy connectors are adjacent in an ordinary dumbbell but not a subdivided dumbbell. Every D vertex is the center of exactly one heavy wedge triple, either T2 or (when the heavy graph includes an actual heavy triple) T3. A T3 triple is an isolated triangle component of the heavy graph with three D vertices.

## 2. Select heavy-edge phases
Color every T3 triangle nonmonochromatically. Alternate heavy-edge colors on every even cycle. On an odd cycle containing at least one S vertex, alternate except for one named same-color wedge at an S vertex. This wedge is not an allowed heavy-wedge triangle, so every actual T2 wedge on that cycle is mixed and places no restriction on its light edge. On every remaining odd cycle (all D, not T3), alternate except at one named wedge; its phase is free as in the incidence-seven proof.

A T2 triple with two equal heavy edges forces its light edge to the opposite color; mixed heavy edges leave it free. If a light edge belongs to T2–T1 or T2–T2, it has at least one special endpoint, which is an S vertex. Every T2 containing that pair is then centered at a D vertex heavy-adjacent to that S vertex, so its heavy cycle contains S and its wedge is mixed by the preceding rule. Thus ALL light edges of these two types are free of T2 constraints.

## 3. Decoupled completion
Every T0 triangle has three light edges of type T0–T2. The only forced colors arise from the one named wedge in a pure-D odd cycle. Each T0 triple with all three edges forced meets three distinct such cycles, because each cycle has at most one forced wedge and each T2 has exactly one light edge. Choose the three free phases so these colors are not all equal, independently across triples. If at least one edge of a T0 triangle is free, finish it with both colors. This colors all T0–T2 edges.

The T1 constraint graph has a node at each T1 triangle, and edges for T1–T1 light pairs. Each node has two light-pair slots, so components are paths or cycles (isolated nodes treated as length-zero paths). Vacant endpoint slots correspond to T1–T2 light pairs, which are all free as proved. At each node the one heavy-edge color forbids a single equal assignment to both light slots. Therefore alternate colors down each path (including its free boundary slots) and around even cycles; on odd cycles place the one repeated color opposite the heavy-edge color at that node. This satisfies every T1 constraint. Any remaining T2–T2 edges are free and may be colored arbitrarily. Every T2 triangle then has both colors, completing the selector.

The key distinction from ordinary dumbbells is that the subdivided midpoint is a *free site for an odd-cycle phase defect*. It allows all cycles containing S to spend their parity defect outside the actual wedge constraints, so a new path boundary cannot create a forced conflict.

## Exact eight-edge link frontier
For any inclusion-minimal nonselector, pair codegrees are at least two and every vertex link is non-universally extendable as established in 000111. There are exactly 22 connected minimum-degree-two simple graphs with eight edges (v=5,...,8); for each, test all 256 precolorings and all assignments of vertex colors. Ten fail universal extension. Their explicit edge lists, degree patterns, failing counts and one bad bitmask are:
[{"v":5,"e":8,"deg":[4,4,3,3,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3]],"bad":36,"w":20},{"v":5,"e":8,"deg":[4,3,3,3,3],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[2,4],[3,4]],"bad":24,"w":28},{"v":6,"e":8,"deg":[5,3,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[4,5]],"bad":14,"w":56},{"v":6,"e":8,"deg":[4,4,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,5],[4,5]],"bad":4,"w":92},{"v":6,"e":8,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,5],[2,5],[3,4]],"bad":12,"w":28},{"v":6,"e":8,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,5],[3,4],[3,5]],"bad":10,"w":28},{"v":6,"e":8,"deg":[3,3,3,3,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,4],[3,5],[4,5]],"bad":6,"w":97},{"v":6,"e":8,"deg":[3,3,3,3,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[1,4],[3,4],[3,5],[4,5]],"bad":8,"w":82},{"v":7,"e":8,"deg":[4,2,2,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[3,5],[4,6],[5,6]],"bad":2,"w":99},{"v":7,"e":8,"deg":[3,3,2,2,2,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[3,4],[4,5],[4,6],[5,6]],"bad":2,"w":108}]
At v=8 the link is a cycle, so all choices extend. Disconnected cores with eight edges can only split as 3+5 or 4+4, both universally extendable by the earlier link lemma. The final listed v=7 case, S, has exactly two failing precolorings like D, but the global theorem above removes all mixtures of those two. The other nine incidence-eight cores, and their interfaces, remain future targets.

## Three historical crosswalks
- [Bridge vertex analysis and selection rules](https://github.com/eliottcassidy2000/math/commit/8ea414a8b9ca54aa7b490fdac3c59f4cd45fe2a4): the new bridge midpoint has an exact distinct role in the link, with two heavy neighbors rather than one.
- [July odd-cycle phase slip](https://github.com/eliottcassidy2000/math/commit/cadf40e87d2659fd5515605de20728291e6e7149): each heavy odd cycle spends only one phase slip, and a subdivided dumbbell gives a site where the slip is not measured by any actual heavy wedge.
- [Odd-cycle packing rotation phases](https://github.com/eliottcassidy2000/math/commit/80cd704e513dd94c662a60a3cac051c4ed05d2e1): the surviving pure-D phase constraints are a three-wedge partition, while mixed cycles are unconstrained at their defect site.

This is an additional incidence-eight subclass extending the recent all-seven theorem and Erdős's all-six theorem. Unrestricted #151 remains open.
