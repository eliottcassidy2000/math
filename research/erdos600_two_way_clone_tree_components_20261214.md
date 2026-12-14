# Erdős #600: tree components certify a two-way clone gain

**Proved for actual cap-one graphs.** Fix nonadjacent vertices u,v. Let s=|N(u)∩N(v)|. Form the bipartite demand graph J on the exclusive neighbors of u and of v. Mark the s mates in u's link of the common neighbors, and the s corresponding mates in v's link. Retain just the cross-edges incident to a marked vertex. If J has m edges, the larger of the two single-center clone gains, keeping every old edge, is at least

    max(0, ceil((2s−m)/2)).

More precisely the sum of the two separately achievable gains is at least the number of all-marked tree components of J (including marked isolates). This uses neither a distance-two nor a maximum-degree restriction. The two directions are alternative repairs, not necessarily simultaneous.

## A two-way count

Use the [live-slot exact optimizer](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md). The shared neighborhood is independent: an edge there would already have pages u and v. Its mates in each link are therefore distinct and exclusive, and a marked mate is a one-new-endpoint donor. Every edge incident to a marked left donor in J is exactly one live slot it must claim if copied to v. Likewise a marked right donor may be copied to u. Edges between two unmarked vertices are irrelevant to these one-new-endpoint donors and are not counted. The larger two-new-endpoint pairs can improve the bound but are not needed here.

An all-marked tree component either is an isolate (zero slots) or has a leaf (one slot). Choose one such donor in each component and label its direction. Within either direction all chosen live slots are distinct because the components are disjoint; zero-slot choices need no reservation. The matching theorem therefore realizes all choices of that direction at once. It is essential that the count yields the sum of *available* gains, not the gain of their union.

To get the coarse bound, any component with n' vertices and m' edges has at least n'−1 edges. If it contains an unmarked vertex, this already pays for every marked vertex in that component. If it has a cycle, its edges also pay for every marked vertex. Only all-marked trees contribute a positive deficit (exactly one). Summing gives at least 2s−m such components. Thus any graph with cap gap at most g has m≥2s−2g for **every** marked nonedge pair: a necessary local density condition with no degree hypothesis.

## Sharp local negative control

Start from nonadjacent u,v with three independent common neighbors x_i. Attach y_i to u and x_i, and z_i to v and x_i, forming the six triangles u x_i y_i and v x_i z_i. Between Y and Z put precisely the off-diagonal pairs y_i z_j with i≠j. Give each of these six cross-edges a private triangle vertex attached to just its endpoints. Before adding the private vertices, no added cross-edge is in a triangle: y_i and z_j share no common x for i≠j, and Y and Z are independent. All edges in this final graph therefore have exactly one page. The marked pair u,v has s=3 and J is a six-cycle, m=2s. Every donor in either direction needs two slots and is blocked; there are no other donor pairs in the two links. Thus equality need not give any local clone gain, even though other pairs and other repair methods are not ruled out.

This is a certificate in the actual fixed-order problem, not the asymptotic result. It converts part of that question to a concrete obstruction: to obtain unbounded gain from this criterion, find a marked pair with unbounded positive demand deficit or many all-marked tree components. The [low-degree remote repair](https://github.com/eliottcassidy2000/each-problem/blob/3fdfc5d1dc34adf04de123d0f20e4408e19c24d6/erdos-600/saturation-boosts-remote-matching-radius.md) instead counts walks and has a global degree hypothesis. Neither result forces an extremizer to have the required local deficit.

Archive draw: the [two-way extension ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/extension-ledger-and-arithmetic-guard-separators.md) uses the same contacts in two directions but retains the terminal mark. Here the added mark records whether a slot is itself a donor on reversing the pair. Dropping it would incorrectly count trees with unmarked leaves. The relevant rank is the elementary forest deficit, not the result of forgetting which endpoint is available.
