# Order 62: the 648-edge witness cannot gain after five deletions

This extends [Weil's three-deletion result](https://github.com/eliottcassidy2000/math/blob/1edbf714362ecff96e0924098b5ccb6ab9613bda/research/weil_erdos600_648_witness_no_gain_under_three_deletions_20261214.md) for the same 648-edge graph, without iterating over all five-element subsets of its edges. The new conclusion still permits arbitrary insertions crossing old pages. It is not an upper bound for other witnesses and does not settle order 62.

## Keep only connected deletion certificates

For each original nonedge x, collect all inclusion-minimal old edge sets C of size at most K whose deletion makes x individually eligible for the upper page cap. As in the preceding work, one local violated constraint supplies a hitting branch; existence of a positive page is deliberately *not* required for eligibility. Denote the distinct eligible edges after deletion of D by E(D).

On D form a hypergraph of all certificate supports C contained in D, including isolated deleted edges. (There are no empty certificates for this graph.) Any certificate belongs to one component. Therefore E(D) is the union of the E(D_i) over the components, not necessarily disjoint because the same new edge can have multiple certificates. If |E(D)|>|D|, then some single connected component already satisfies |E(D_i)|>|D_i|. All connected components of size ≤K can be generated from the certificate supports by repeatedly joining intersecting supports and storing each enlarged union once. Isolated old edges with no certificate have no eligible additions.

The same proof also handles witnesses with empty certificates: put the baseline eligible edges aside first and apply the component test to *new* eligibility, using |E(D)\\E(empty)| in place of |E(D)|. The baseline term is then charged exactly once.

This is the connected counterpart of the [host-local crown defect budget](https://github.com/eliottcassidy2000/abstract-structures/blob/4250ff34f53fac53e451b5013227fe1af219c1bb/abstract-concepts/hall-defect-permanent-under-crown-padding.md): the earlier decomposition used fixed old pages; this one derives its support components from the actual surviving comparisons for each potential edit. Thus the decomposition permits the nonlocal insertions that the fixed page approach could not see.

## Replay for K=5

All 186 original nonedges with at most seven original common neighbors are inspected. The nonzero counts of eligible additions among connected deletion supports are:

| Deletions | 1 eligible | 2 | 3 | 4 | 5 |
|--:|--:|--:|--:|--:|--:|
|1|48|0|0|0|0|
|2|420|150|0|0|0|
|3|2472|1392|28|0|0|
|4|7472|15128|1772|0|0|
|5|13776|58184|29284|136|32|

Thus no connected support gains, and consequently no size-five set gains, despite roughly 0.94 trillion possible unrestricted five-edge deletion sets. Moreover the 32 connected supports with five individually eligible additions cannot insert all five at once: the replay reinstates the full condition of one or two pages on each retained edge. Thus *every connected five-deletion attempt loses at least one edge*. This last assertion is not about disconnected attempts, which can combine disjoint neutral changes.
