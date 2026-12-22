# Arbitrary partial reversal of a residue tree: exact joint phase bank

2026-12-22. Extends [Hadamard's all-reversed tree law](https://github.com/eliottcassidy2000/math/blob/3364f45519ee425ad20fc3f34ceb55b4a58b82db/research/hadamard-gilbreath-reversed-residue-tree-exact-joint-phase-bank.md) to arbitrary edgewise partial reversals, not just stars.

**Theorem.** Let T be a named tree on n>=1 residue vertices, with the same edge toggles in two prime charts. Let F be the subset of edges whose chosen endpoint is reversed in the second chart; the other edges retain their chosen endpoint. Assume all residues outside the tree are occupied in both charts. Let I(F) be the number of vertices of degree at least two in the spanning subforest (V(T),F), including isolated vertices as degree zero. The minimum fixed bank of joint phase pairs covering every orientation is exactly

    n + I(F).

For F empty, cost n. For F=E(T), cost 2n-L where L is the number of leaves. For a matching of reversed edges, the cost is still n: mere sign disagreement is not a surcharge. Only a vertex at which multiple reversed edges meet costs an extra pair.

## Proof

Orient each toggle toward the selected endpoint in the first chart. The vacant vertices are the sources of that orientation. In the second chart reverse F and keep all other edge orientations. A valid phase pair uses a source from each chart.

Upper bound: decompose the spanning subforest F into connected components. The remaining edges, after contracting these components, form a tree (or one vertex). Their orientations agree in the two charts. This quotient orientation has a source component. All edges incident from outside that component point away from it in both charts, so the vacancy test on vertices of that component is exactly the test inside it. For a singleton component use its diagonal pair. For a nontrivial F component use the all-reversed bank from Hadamard: directed leaf cycle, and two incident leaf/internal pairs per internal vertex. The sum of all component bank sizes is n+I(F). This works for every orientation, with no need to know which component is the source when defining the bank.

Lower bound: orient T away from an arbitrary root u in the first chart, so its only source is u. To be a source v in the second chart:
* if v=u, every incident edge must be unflipped, i.e. degree_F(u)=0;
* if v!=u, exactly one incident edge must be flipped, namely its incoming edge on the path from u, and every other incident edge must be unflipped. Thus degree_F(v)=1.

Therefore for each root u with degree_F>=2, there must be a distinct bank pair (u,v) with degree_F(v)=1. By swapping the two charts the same argument forces for every such u a pair (v',u) with degree_F(v')=1. These 2I(F) pairs are all distinct, since an F-internal endpoint and an F-leaf endpoint cannot be exchanged without changing ordered type. For each of the remaining n-I(F) roots u, its forced source row must contain a pair (u,v) with both endpoints of degree_F<=1 by the same source description. Those rows are distinct and none uses any of the preceding 2I(F) pairs. Hence the lower bound n+I(F), matching the construction. QED.

## Literal CRT interpretation

For distinct primes p,q>n, label T by 1,...,n. For edge {i,j}, assign the two offset residues (i,j),(j,i) if flipped, and (i,i),(j,j) otherwise. Include anchor zero and loop offsets covering all residues outside the tree at each prime. The CRT construction in Hadamard's all-reversed note applies verbatim: all other small primes see residue zero, primes exceeding the number of slots cannot be filled, and the two special primes retain a vacant vertex for every orientation. This proves prime-tuple admissibility, not consecutive-prime realization.

## Three archived mechanisms

* [S56 tournament LCA hierarchy](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session56_rmq_lca_connections_20261025/tournament-hierarchy/REPORT.md) separates a local module from its external quotient ports. The all-reversed component may be solved internally only once the quotient source guarantees every exterior edge is outward.
* [Fermat mixed-sign rooted Habiro forest](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/fermat_habiro_mixed_sign_allocation_rooted_forest_20261210.md) retains the actual marked signed forest rather than just the number of negatives. Here I(F) likewise sees how the flipped edges meet, not merely the number of flips.
* [Erdős 600 Hall gauge tree bundles](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/erdos600_hall_gauge_tree_parallel_bundles_optimal_marks_20261214.md) separates a forest-local budget from its boundary condition. Here the boundary condition is the source of the contracted tree, and the lower bound is the two distinct root obligations.

The result requires a common underlying tree and arbitrary edgewise flip mask. It does not assert the formula for different trees, arbitrary graphs, or arbitrary many charts.
