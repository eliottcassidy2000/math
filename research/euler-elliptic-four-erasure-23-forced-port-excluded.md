# No forced outside-parity port in a 23-lane four-erasure bank

By the [23-lane lower-bound reduction](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md), all nine named rows have weight six or seven. Pin a seven-row R. Recall the [port functional](https://github.com/eliottcassidy2000/math/blob/dbaf5c5fe0c83d20113e008b4db802f8f817ac22/research/elliptic-four-erasure-23-qr-port-parity-collisions.md) L_i: parity of the six inside coordinates other than port i, as a function on the outside projection. Suppose a port has L_i equal to the outside parity functional.

For every codeword, its full parity then equals **its bit at i**: the outside bits and the other six inside bits cancel in pairs of parities. Therefore every weight-seven named row includes i, and every weight-six row excludes i. This includes R itself. Delete lane i. Now all nine named rows weigh six on 22 lanes. Every pair of rows meets at most once: before deletion, a pair with either row of weight six met at most once by the named outside-distance-five condition; a pair of weight-seven rows met at most twice but loses the common i.

There are 54 incidences distributed over 22 lanes. Even the most balanced distribution (12 degree-two lanes and 10 degree-three lanes) accounts for 42 shared row pairs, exceeding the available 36. Contradiction.

## Search consequence

No same-port triple can occur (all 56 force outside parity). Of the 198 initially compatible same-port pairs, the 94 that uniquely force outside parity are forbidden; a remaining pair fixes its port functional to the *other* solution. So a single-port seven-row can share with at most one other such row. This deduction applies to all the remaining weight profiles at 23, but not to unrelated pairs in different ports and it does not yet settle the 23-lane problem.
