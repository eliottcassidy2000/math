# A minimum cut selects which triangle packets to retire and clone

**Actual cap-one hosts.** Fix nonadjacent receiver v and donor u. One can choose which original triangles through v to delete, and which whole donor pairs to copy to v. The best gain subject to *no retained cross edges between exclusive donor and receiver endpoints* is exactly a minimum cut on the two lists of matched pairs. This degree-free optimization combines [clearing all receiver packets](https://github.com/eliottcassidy2000/math/blob/f6295036e05514e9595f33dc88f9ea2d8838ccfa/research/erdos600_triangle_packet_clone_degree_imbalance_20261214.md) with the [keep-all live-slot approach](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md). It can have positive gain when the all-clear exchange loses edges and the keep-all donor move is blocked. It does not optimize arbitrary repairs.

## The exact constraint before the cut restriction

Write A=N(v)\N(u), B=N(u)\N(v), and Z=N(u)∩N(v). Z is independent, since an edge in Z would already have two pages. Let R and D be the matched pairs in the links at v and u, respectively; each pair contains at most one Z vertex. Choose to retire some receiver pairs and copy some donor pairs. Retirement removes the entire old triangle with its three edges. Donor triangles survive because u,v are nonadjacent and old triangles partition the edges. Copying adds a spoke from v to each selected donor endpoint, unless already present.

In the enlarged link at v, the edges are exactly the retained receiver matching, the copied donor matching, and the old A–B edges between selected endpoints. Indeed all other potential within-side edges would violate one of the original matched links; Z vertices cannot carry a third matched edge, as their unique mates on either side are prescribed. Every selected endpoint has at least one link edge. A common endpoint has at most the two matched edges; an exclusive endpoint has one matched edge plus its retained cross edges. Consequently this packet repair is legal *if and only if* the cross graph on selected exclusive endpoints has maximum degree at most one. Away from v every surviving old edge already has its original page, except precisely the retired base edges which were deleted; it can gain at most the one new page v. No forgotten old edge loses its only triangle.

## Forbid even isolated crosses: the optimum is a cut

In this subfamily put a node at each receiver and donor pair. A receiver node on the source side means retire; a donor node on the source side means copy. Add capacity 2 from the source to each donor, and capacity 3 from each receiver to the sink. Add an arc from a donor pair to a receiver pair:
- with prohibitive capacity if an old B–A edge joins their exclusive endpoints;
- with capacity 1 if they share a Z endpoint.

The latter arc prices the duplicate spoke if the donor is copied but the receiver's triangle is retained. The exact gain is twice the number of copied donor pairs, minus three per retired receiver pair, minus one per such duplicate spoke. This is 2|D| minus the cut capacity. Use any prohibitive capacity larger than 2|D| (the all-sink baseline costs 2|D|). Minimum cut is therefore exact in this subfamily and gives a certified lower bound for unrestricted packet repair. If the entire old exclusive cross graph already has maximum degree at most one, retaining everything and copying everything is legal in the larger family and gains d(u)−|Z|.

## Concrete separation from the two endpoint repairs

Use four receiver pairs with mutually disjoint endpoints and five donor pairs disjoint from those eight endpoints. Include their required triangles with v and u. Choose one exclusive endpoint from each of the first two receiver pairs, and one from each donor pair. Put all ten cross edges between the five chosen donor endpoints and the two chosen receiver endpoints. Give each cross edge a distinct private triangle vertex; before adding these vertices no cross has a page, because the chosen endpoints on either side are independent. This is a cap-one graph. Every donor pair is blocked when all receiver triangles are retained: its marked endpoint already has two live cross slots and would also need its donor mate. Clearing all four receiver triangles costs 12 and copying adds only 10. But retire just the first two, keep the others, and copy all five. The cost is 6, the gain from the spokes is 10, and the net gain is 4. The cut finds exactly 4: any nonempty copying in the zero-cross subfamily requires the same two retirements.

## Archive transfers

- [Square-sum prime ports and the Ferrers seam](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md): retain both marks and separate their overlap from true cross interference; those become capacities 1 and prohibitive respectively.
- [Collatz reset debt](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/05-knowledge/results/collatz_reset_debt_20261015f.md): the cheapest repair can retain an unaffected core and pay only a shared reset, rather than clearing every row.
- [Low-cycle tournament cut reduction](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/session197/lowcycle/C2_CUT_REDUCTION.md): freezing a boundary permits several locally valid pieces to compose. Here the old matched-link labels, not the unmarked degree sequence, are the sufficient boundary.

Still open: does every large cap-one extremizer contain a pair with unbounded cut-certified gain? The min-cut construction alone does not answer that question.
