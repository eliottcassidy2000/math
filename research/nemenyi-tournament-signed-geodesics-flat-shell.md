# Signed tournament parity geodesics confined to one weight shell

The [signed parity metric](https://github.com/eliottcassidy2000/math/blob/8a655faf9f5fcca63d1c4c3ed6fc1c147e2a7ffe/research/weil-tournament-signed-parity-distance-and-square-sum-odd-circuit.md) distinguishes the vertex parity vector from the total backward-arc bit. The [Catalan weight-ceiling note](https://github.com/eliottcassidy2000/math/blob/f4e34bdde69189cef3fb8f85425f1202b09e04e6/research/nemenyi-tournament-parity-geodesics-catalan-no-overshoot.md) counts the ordinary shortest lifts. Here we prescribe the *opposite* arc bit and ask how many of the longer geodesics can stay at the endpoint weight every step.

Take n≥3 labels and equal-weight endpoint parity words differing in 2r≥2 positions. There are r removals and r additions, with n−2r unchanged coordinates. Prescribe total flip parity opposite to r mod 2. The shortest length in the full signed graph is r+1, by the signed metric. From any specified starting labeled tournament, the number of shortest ordered sequences which never leave the common weight shell is exactly

    (r!)² r(r+1) [ (n−2r)/2 + (r−1)/3 ].

For the Petersen case n=5,r=2 this is 20 of 60 shortest sequences: 12 through a two-edge path and 8 through a star.

## Count the required relative orders

Any r+1-edge edit graph with the right boundary has only two degree units beyond one per changed label. Hence it is either a two-edge path through one unchanged coordinate plus a matching, or a three-star centered at a changed coordinate plus a matching. No shortest list repeats an edge, since cancelling two repeated flips leaves both target marks intact.

In the path case, the path endpoints must have opposite initial statuses, and the unchanged center's initial status determines which of its two edges comes first. There are n−2r choices of center, r² opposite pairs and (r−1)! ways to match the remaining changes with opposite signs. Exactly half of the (r+1)! orders keep the shell: the matching edges can be placed anywhere but the two path edges must appear in the correct relative order. This gives the first term.

In the star case pick a center, one of 2r. Its three leaves must have statuses opposite, same, opposite relative to the center's initial bit, in that order. Choose two opposite leaves in binom(r,2) ways and a same-status leaf in r−1 ways. Match the remaining labels with opposite status in (r−2)! ways. Exactly two of the six orders of the star edges work, since the two opposite leaves can be exchanged but the same-status leaf must appear second. This gives the second term, interpreted as zero for r=1. These are the only constraints: matching edges are independent of the local path or star, and every listed step now toggles one active and one inactive label.

An integer dynamic replay on the fixed-weight parity graph checked 35 (n,r) choices through n=12 with the endpoints of weight r. The count does not depend on the statuses of unchanged coordinates because a path center changes only the required order, not its count. The result concerns named arc flips and their parity read, not unrooted tournaments or Fermat-prime compositeness.
