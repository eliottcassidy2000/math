# Reversed residue trees: exact joint-bank cost after arbitrary erasures

Take [Hadamard's two-chart reversed tree](https://github.com/eliottcassidy2000/math/blob/3364f45519ee425ad20fc3f34ceb55b4a58b82db/research/hadamard-gilbreath-reversed-residue-tree-exact-joint-phase-bank.md). A phase is a distinct ordered pair of vertices, usable if its first endpoint is a source and its second a sink. Let n be the number of vertices and L the number of leaves. An e-erasure bank must hit each orientation with at least s=e+1 distinct pairs. The exact minimum is
```
s(2n−L), if 1≤s≤L−1;
impossible, if s≥L.
```
With named pairs and arbitrary allowed-pair restrictions, a bank succeeds exactly when its leaf subgraph has at least s directed arcs across every nontrivial outward cut and each internal vertex has at least s contacts with leaves in **each** direction. Internal-to-internal pairs do not help these tests. For s=1 this recovers [Neményi's Hamilton-cycle classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797907371610129), not just the base cost.

## Exact bank characterization

Orienting all edges toward one internal root forces its incoming pairs from leaves. Reversing forces its outgoing pairs to leaves. For a nonconstant leaf bipartition S, choose an orientation whose entire source set is S and whose entire sink set is its leaf complement. Neményi extends a directed source-to-sink path by adding one leaf at a time. An independent flow construction is to give leaves in S positive injections and the other leaves negative ones, total zero, and avoid zero net injections on all edge sides. Each side of a tree edge contains a leaf and is a proper subset of all leaves, so every prohibited zero is a proper hyperplane in the relative-open feasible cone. Orient each edge by the sign of its net flow. Conservation and nonzero edge flows give both directions at every internal vertex. This realizes every directed leaf cut without introducing extra endpoint options. Conversely mixed leaf states are covered by the leaf-cut condition; with only source leaves (respectively only sink leaves), choose any sink (respectively source), which necessarily is internal, and its s relevant contacts suffice.

The leaf singleton cuts require at least s outgoing leaf arcs per leaf, hence sL arcs. The internal tests add 2s(n−L) distinct arcs. A singleton sink leaf can have at most L−1 source leaves in the orientation toward it, which proves impossibility beyond this range.

## Sharp construction

Order leaves cyclically and use the arcs from each leaf to its next s successors. For each internal vertex use any s distinct contacts in each direction. The cyclic digraph crosses every leaf cut in at least s arcs, as follows. Let d divide L be the smallest period of the cyclic membership word of the cut. We have d≥2. A shift by k crosses the cut unless d divides k; when it crosses, it contributes at least L/d outward arcs because the word repeats L/d times and there is at least one outward transition per period. If d=L all s shifts cross. Otherwise L/d≥2, and at least s−floor(s/d) of the shifts cross, giving at least 2(s−floor(s/d))≥s. This meets the lower bound. As a small two-branch control, for edges 01,02,03,04,15,16, exhaustive testing of all 64 orientations gives minimum usable-pair counts 1,2,3,4 for the constructed banks of sizes 9,18,27,36. This is a fixed phase-erasure model, not noisy adaptivity and not actual prime adjacency.

## Three archive transfers

- [Eight-fibre seam cuts](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/additive_seam_sparse_edge_connectivity_20261213.md): preserve the actual crossing multiplicity, not merely the quotient's connectivity. Our witness orientations force every crossing count.
- [Ribbon condensation correction](https://github.com/eliottcassidy2000/math/blob/8a67e09fc7f35a0bf98e5f5eb1cee61f83193cb9/04-computation/experiments/ribbon_spectrum_20261104/PREDICTIONS.md#correction-same-session-2026-11-04-before-any-enumeration-result-was-used): contour or interval cuts can miss a genuine separation. The tree-flow witness tests all leaf subsets, including disjoint cyclic pieces.
- [July parallel-class circulant cut ledger](https://github.com/eliottcassidy2000/math/blob/557a155bfe8e79b1ea769caebf4ba947aba6a36b/05-knowledge/hypotheses/HYP-7097-circulant-maxcut-proof.md): shift-by-shift crossing accounting suggests counting how often translation changes membership. Here the cut's period is enough to force a sharp minimum, not a statement about that ledger's max-cut conjecture.

Sufficiency is purely local in the two reversed residue charts; the CRT construction in the preceding note applies unchanged to these banks.
