# Nested fresh closure tapes: one-vertex growth and two endpoint orders

November 30, 2026. Companion to the [two-portal reset](../closing_arc_order_two_portal_reset_20261130/README.md). There are two different upgrades: grow by one vertex at a time with fixed readout polarity, or offer either endpoint order for every free pair. Both constructions preserve the earlier tape and work for arbitrary online read schedules. Counts refer to named closure arcs, not all Hamilton cycles.

## 1. One new vertex at a time

Keep the first and last spine vertices of the two-portal lemma fixed. To extend the tape, insert a new vertex z into an interior spine edge u→v, prescribe u→z→v, prescribe x→z→y, and retain the retired edge u→v. The portal rules for old vertices do not change because the spine endpoints are unchanged. All four new prescriptions touch z. Old free pairs stay free, retain their relative spine order, and get the refreshed Hamilton witness by the same skipped-interval formula. At old order N the new vertex introduces N pairs, of which exactly four are reserved, so the tape gains N−4 independent bits. Starting with the five-vertex portal board, at order N≥5 the nested tape has 1+(N−5)(N−4)/2 free bits. Each completion is strong.

This is actual growth, not just a family of unrelated increasing boards. A previously queried bit never changes, and even an old unqueried bit is never turned into a prescribed path arrow. Endpoint order in this version is selected by the persistent spine order (from later endpoint to earlier).

## 2. Allow either endpoint order, with a three-phase wheel

Replace the vertices of a wheel with even rim size r≥8 and hub h by directed triangles, with phases a modulo 3 and internal arrows a→a+1. Entering at p and visiting the block in cycle order ends at p−1. For successive rim blocks i,i+1, make clockwise the flexible direction if i is even, counterclockwise if i is odd. If this designated direction goes from block s to t, fix the pairs

    s_a→t_a,  s_a→t_(a+1),  t_a→s_(a+1)  for every phase a.

These are nine distinct pairs. They permit entrance shifts −1 or 0 along the flexible direction and only 0 in the opposite direction. On each spoke fix i_a→h_a and h_a→i_(a+1), six pairs, with shifts −1 toward the hub and 0 away from it. All other pairs stay free. The total at N=3(r+1) is 3(r+1)+9r+6r=6N−15 fixed arcs.

For ordered endpoints in distinct rim blocks a,b, take the block order

    a, a+1, …, b−1, h, a−1, a−2, …, b

interpreting each of the two rim lists as traveling in its displayed direction and starting with a singleton first block if b=a+1. These are disjoint rim intervals. There are r−2 rim transitions; each of the two intervals alternates flexible and rigid transitions, so there are at least (r−4)/2≥2 flexible ones. Taking the −1 option zero, one or two times gives all three last-block entrance phases. The prescribed start is used as the first phase, and the final entrance is one ahead of the prescribed endpoint. If one endpoint lies in the hub, use a single clockwise sweep of the rim, with the hub first or last. Again there are at least two flexible steps. Every free pair belongs to one of these cases, in both orders; the construction avoids all free pairs while traveling through the board.

There is a fixed Hamilton cycle: on h,0,1,…,r−1,h, the two spokes together shift −1; use exactly two more −1 shifts on flexible rim transfers. The total is zero, allowing the circuit to return to its starting hub phase after using every vertex. Thus all completions of the wheel are strong.

## 3. Grow the wheel without taking back a bit

Insert two blocks between the last rim block and 0, in that order. Retain the retired nine-arc grid and otherwise use the rule for the new rim. The alternation survives because two blocks are added. All new orientations involve new vertices; the witness construction uses none of the retired grids. The six new vertices introduce 6N+15 available pairs, of which 45 are prescribed (6 inside triangles, 27 around the rim, 12 on spokes). Hence the tape gains 6N−30 fresh pairs. Starting at r=8 with 27 vertices and 204 bits, this is an infinite nested tape with both endpoint orders, still giving sqrt(2L)+O(1) vertices for L bits.

The AMM interpretation is literal: independently orient each free pair with the unknown bias p measured relative to a fixed persistent ordering. A witness is chosen using the order corresponding to that polarity convention. An adaptive rule may query any still-unused bit, and a stopping rule needs no predeclared tournament size. Its sampling law is unchanged. To retain the Collatz endpoint condition use the separate carry-cell extractor; no choice of endpoint order removes that arithmetic guard.

Run node replay.js for persistent labels, both endpoint orders in the wheel, the fixed Hamilton circuit, and the one-vertex extension.
