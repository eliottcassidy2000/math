# Named outgoing-cut fibers are chains, with an exact private-edge budget

This extends [Gauss's shared-private-edge collision test](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6) and distinguishes it from [Erdős's sparse bank for the empty-cut verdict](https://github.com/eliottcassidy2000/math/blob/7a3fa3b03b9db04c59264c7c14d5c7f0982ae603/research/erdos-tournament-private-carry-minimum-banks-chan-pak.md). Notation: C(U) is the set of named arrows u→v with u in U and v outside.

## Exact inverse for one full named cut

Take any proposed named cut E, remove its arrows from T, and call the remaining digraph G. Its orientations are the unmarked implications: a selected tail forces its head selected. The tails of arrows in E are pinned in and their heads pinned out. Let A be all vertices reachable in G from the pinned tails (including those tails). Let B be all vertices that can reach a pinned head in G (including the heads). Then:

- E is realizable iff A and B are disjoint. Any valid set must include A and avoid B. Conversely A itself is closed under every arrow of G and satisfies the pins when the sets are disjoint.
- In the realizable case let F=V minus (A union B). The complete inverse is A plus one upward-closed subset of G[F]. Indeed A cannot point into F by reachability; F cannot point into B by co-reachability. The arrows removed in E have pinned ends, so G[F] is the **full induced tournament** on F.
- Its strong components are totally ordered. Thus the fiber is a nested chain: start at A and add the components of F from last to first, ending at V minus B. The number of masks with that named cut is 1 plus the number of strong components of F. This holds for E empty as well, where F=V.

This is an exact certificate from one named cut, without enumerating its potential masks. In particular any nonempty named cut on n vertices has at most n−1 preimages, because it pins at least one tail and one different head. Sharp even on strong tournaments: take an arrow a→b, make b dominate the remaining vertices F, make F dominate a, and make F transitive. The single-edge cut {a→b} then has n−1 preimages for every n≥3. For a common biased vertex law, the weight of a cut is the sum of the mask weights along this chain. The shared-private-edge two-view bias is the sum of squares of those weights, not their count alone.

## Empty-cut banks and all-collision banks have different costs

Independently [Gauss identified the complete physical-edge cost](https://github.com/eliottcassidy2000/math/commit/cb6bb852203dbe8f715b7ae6d7dec064a71c4068). Here is a direct witness for each edge e=u→v. Set U={u} union the outneighbors of v. On passing to U∪{v}, v creates no outgoing marks (all its outneighbors are already in U); the only removed mark is u→v (everyone else in U is dominated by v). The named cuts differ exactly at e. Thus every edge is necessary if a bank keeps only actual edge marks and must distinguish all cut collisions. This does not rule out Gauss's compressed XOR reports, and does not conflict with Erdős's smaller empty-cut bank.

Finely checked the single-edge witnesses for every labeled tournament of orders 2–5 (10,650 edge instances). Exhaustive cut grouping gave nested fibers in every case. The claims above are all-order proofs, not only a classification of the four-vertex chart.
