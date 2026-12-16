# The two named grid margins recover cross-packet transport by linear programming

**Conditional on the 90-site equality layout.** Given the named five-packet anchors and each five-packet's grid-column or grid-row coverage mask, the cross-packet graph is the unique **nonnegative real matrix** with the two named margins. No integrality, graph constraints, or zero-packet observations need be supplied to the decoder. This does not exclude a minimum word or settle Moore-57.

Write X for the true cross-packet adjacency matrix, N+ and N− for the sign-specific 45-by-90 incidence matrices of named anchors. The two masks are the complements of X N−^T and X^T N+^T: a packet and an opposite-sign support point have a unique common neighbor, either an opposite five-packet or a grid vertex in the named row or column. The proposed decoder is the linear feasibility problem Y≥0, Y N−^T=X N−^T, N+Y=N+X. Its inputs are the evaluated margins on the right, not X. A rational feasibility algorithm recovers X from these data.

Assume another solution Y. Draw the **decrease graph** on entries where X>Y; these are actual edges of X because Y≥0. At every row or column where the solutions differ their difference has both signs (each incidence column has size five). Pick an increasing packet there. Each of its five anchors must also occur in some decreasing packet by the margin equation; distinct five-packets intersect in at most one anchor, by no four-cycles in the original graph. Thus every changed row and column loses at least five actual edges, even when the proposed changes are fractional.

Let k be the smaller changed bank and l≥k the larger. In the original graph each changed packet has opposite-packet degree a+3, so a≥2. The [neighborhood and edge budget](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md) gives at most 50 same-sign edges per sign. Hence k≤50.

The l centers in the larger bank consume at least 10l distinct pairs among the k packets, since each center has at least five decreased edges and no two centers can share two neighbors. Three disjoint exclusions price the remaining pairs:

- **Common support point.** The k packets have 5k incidences with 45 points; summing pair counts and applying Cauchy gives at least 5k²/18−5k/2 forbidden pairs, with no repetitions.
- **Same-sign edge.** At least max(0,2k−50) edges have both endpoints in the bank: the sum of same-sign degrees there is at least 2k, and counts each edge at most once plus the induced edge count. Such a pair cannot have a common neighbor, by no triangles.
- **Common zero-packet.** Every changed packet has 19+3a≥25 neighbors among the 955 zero-packets. If d_z is the number of changed packets neighboring z, then summing binom(d_z,2) gives at least max(0,25k−955) more forbidden pairs. They cannot repeat or overlap a common-support pair (no four-cycle), or overlap an adjacent pair (no triangle).

Therefore
```
10l ≤ 2k²/9 + 2k − max(0,2k−50) − max(0,25k−955).
```
Ignoring the last two terms first gives k≥36. After subtracting 10k the right side is convex between breakpoints on [36,50]. At 36, 955/25, and 50 its values are −22, −1738/225 and −1705/9 respectively, all negative. Contradiction.

This closes the 41-packet ambiguity from [Poincaré's named pair bound](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md). The improvement is to use the original graph's *zero-packet* pair capacity, though the LP never sees those packets. The earlier [relaxed two-margin bound and spectral endpoint](https://github.com/eliottcassidy2000/math/blob/1e28cae0cb7b3f77ed116924d0c0b5aa8f966c57/research/moore57-support90-two-named-grid-margins-force-large-packet-trades.md) remains relevant when no zero-packet law is available. The three archive transfers there are pinned-end arms, ordered pooled boundaries, and tight Fermat traces.
