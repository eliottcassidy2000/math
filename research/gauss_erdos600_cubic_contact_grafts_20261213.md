# Erdős #600: paid two-donor grafts in cubic contact graphs

[Weil's exact endpoint test](https://github.com/eliottcassidy2000/math/commit/6106a32c832299bf3708eb19d177033bf10524ef) and [Kaczynski's degree-two grouping](https://github.com/eliottcassidy2000/math/commit/4bc940cf989e677dad6a0f71942af9b70dc98052) keep actual participants, rather than only Hall capacity. The atlas's [one-spoke graft](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos600-one-spoke-neighborhood-graft.md) and [hidden-interaction card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) give the same rule for choosing marks. The next case is degree three, where a single donor has one overloaded endpoint but two donors can pay the same recipient.

Let G be any graph with exactly one triangle per edge. Fix a central oriented edge and form Weil's donor and recipient link-pair graph (B,A). Assume its maximum degree is at most three and it has no four-cycle. Call a donor *split cubic* if it contacts three distinct recipients through one actual edge per panel, with two edges incident to one of its endpoints and one incident to the other. Write s for the number of these donors and a=|A|.

**Theorem.** One same-order cap-two repair gains at least
```
ceil(max(0, 2s-a)/62) - 3
```
edges. In the cubic case with both shores of size m and every donor split, this is at least ceil(m/62)-3. In a bounded-gap extremal subsequence, the local condition thus forces s≤a/2+O(1) anywhere maximum degree three and no four-cycle hold. This is not a proof of the full #600 gap.

**Proof.** At each split cubic donor mark the two recipient contacts incident to its overloaded endpoint. There are 2s marked incidences. If t recipients get at least two marks, then 2s≤(a-t)+3t, so t≥(2s-a)/2. At each such recipient choose two of its marked donors and pay that recipient once, deleting its entire rooted triangle. Each selected donor now has two remaining contacts and they hit different actual endpoints. The two donors have no other recipient in common (that would be a four-cycle). The surviving contact graph between the chosen donor endpoints and the unpaid recipient endpoints is therefore a matching. Each gadget has gain 2+2−3=1 before the common cost of the central triangle.

To combine gadgets, reserve all recipients within distance two of each gadget center that its chosen donors contact, including the paid center. Centers at distance greater than four have disjoint reserves. They also have disjoint donor pairs. A greedy choice of a center discards at most 1+6+24=31 candidate centers including itself: in a subcubic bipartite graph the recipient vertices are at even distances and at most 3·2 and 3·2³ occur at distances two and four. Choose at least ceil(t/31) centers. The union of the surviving contact matchings is a matching, by disjoint reserves. Pay the central cost three once. If the stated gain is negative, the original book-one graph is already cap-two legal.

**Exact conflict graph.** Instead of packing closed radius-two balls, for each favorable center keep its one chosen gadget and actual reserve. Join two gadgets exactly when their reserve sets overlap. An independent set is safe. This narrower packing can be used even with four-cycles, provided the two chosen donors at each center have no overlapping actual endpoint at any surviving recipient. In the complete 3-by-3 contact graph the mark counts alone do not certify this; testing the actual endpoints matters.

The [Erdős #600 question](https://www.erdosproblems.com/600) remains open. The next all-order test is whether an extremizer must supply one large set of split donors or whether unsplit contacts force a different global repair.

## Euler's neutral three-donor bundle: exact endpoint classification

[Euler's pair-level multigraph reduction](https://github.com/eliottcassidy2000/each-problem/commit/57d06cbea64d0a0111cad8d6bc639a3292ff390e) leaves an isolated three-parallel-edge bundle, a K_(2,3) pair-contact component. The following exhausts when the actual endpoint rule improves it. Work before the shared central cost.

* If any donor has disjoint endpoint supports for its two panels, move it alone and gain two.
* If two donors have disjoint contact supports on one recipient pair, pay the other pair and move those two donors, gaining one.
* Otherwise, every donor has overlapping supports at its two panels, and for each recipient pair there is one endpoint hit by **all three** donors. The latter follows because pairwise-intersecting nonempty subsets of a two-element set have a common element. These conditions are sufficient for exact neutrality in both orientations.

For sufficiency forward, with no payment no donor can move even alone. With one paid pair the other pair permits at most one moved donor, costing more than the two new spokes. With both pairs paid the gain is at most 6−6=0. For the reverse, paying fewer than two old donor pairs leaves at least two contacts at the same common endpoint of any moved pair, so no move is legal. Paying two or more costs at least six and at most four new spokes are available. Thus a bounded gap forces all but boundedly many isolated triple bundles of a fixed contact graph to have that common-endpoint form: any nonneutral bundles add their gains with one central cost. No global claim that this form cannot occur in an extremizer is made.
