# Arbitrarily many overlap lengths: a weighted residue-graph threshold

Extend [the two-overlap zero-sum Fine–Wilf calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/7f48341cb0070de97559b8bb1ca512479a3fe527/abstract-concepts/gilbreath-two-overlap-lengths-zero-sum-fine-wilf.md). Let a finite set S of positive window lengths be available, with a=min S, g=gcd S. For a tape of L entries, the observer knows every contiguous sum of every length in S that fits. The following gives the exact unseen dimension at every L and the first L at which only the g-periodic, zero-sum core remains (except for the trivial L=0 convention).

## Prefix heights remove the sum constraints

For the difference of two tapes form H_0=0, H_j=sum_(i<j) d_i. An observed K-sum is zero exactly when H_j=H_(j+K). Construct the graph on {0,...,L} with an edge for every such equality. The dimension of the kernel over any field is components minus one; choose an independent height per component other than the one containing 0, then difference back. This is an integral parametrization: no hidden Smith factors in the kernel, and the interval-sum matrix has all nonzero Smith factors 1 (the unimodular prefix change gives an oriented incidence matrix with the column at 0 deleted).

For L>=a-1, all a residue classes occur, and the edges of length a connect all prefix vertices in each residue. Contract these chains. The remaining residue graph uses vertices i=0,...,a-1 and, for each s in S other than a, the edge
```
i <-> i+s mod a   of activation weight i+s .
```
It is present exactly when L>=i+s: the least nonnegative endpoint with residue i is i itself, so no later member of that chain can activate earlier. Discard loops and keep the minimum weight for parallel edges. The number of connected components of the active residue graph minus one gives the exact unseen dimension for every L>=a-1. For L<a no sums fit and the dimension is L.

As L grows, the residue graph eventually has exactly g components, indexed by mod-g residues, because the full set of translations generates that subgroup of the cyclic group mod a. Consequently the **first stable threshold on L>=a-1** is the maximum activation weight in a minimum spanning forest of the residue graph (or a-1 if it has no edges). Kruskal's algorithm gives the entire dimension drop schedule, as well as the exact horizon, without constructing the full tape. This takes O(a |S| log(a|S|)) elementary graph operations. At stability the prefix heights are constant on mod-g classes, so differencing gives the claimed g-periodic core with sum zero in each period.

For example, if S contains a and a+1 and a>=2, the threshold is exactly 2a-1, regardless of which larger windows are also available: the two lengths suffice by the residue forest, and at L=2a-2 the prefix vertex a-1 is isolated (every other endpoint differs by less than a). For arbitrary S, the general forest criterion is exact and does not assume a universal two-length cutoff.

## Recovering the tape with congruence information

If ordered prime residues mod 2q are known and the tape stores half-gaps, any ambiguity has differences divisible by q. The component parameters above can then be chosen integral and scaled by q. Positivity becomes the set of inequalities H_(j+1)-H_j >= 1-base_gap_j; equivalently, difference constraints between component parameters, not necessarily an independent Ferrers box. The graph construction therefore gives a general polyhedral version of the one-window simplex. It is not a proof of prime realization or the Gilbreath prime-2 wall.

## Three archive transfers

- [Tutte obstruction atlas for sparse prime slots](../05-knowledge/results/graph_face_disjointness_tutte_obstruction_atlas_20261210.md) suggests selecting a graph basis of the actual constraints rather than counting observers by name.
- [Voltage-cover two-tour coset selector](../05-knowledge/results/two_tour_voltage_cover_coset_selector_exact_20261210.md) suggests first quotienting the deterministic residue chains before testing the remaining ports.
- [Residual pentagon 2-SAT certificates](../05-knowledge/results/erdos23_roof_residual_2sat_gap_certificates_20261210.md) suggests retaining the constraints between surviving parameters, not treating them as independent coordinates.
