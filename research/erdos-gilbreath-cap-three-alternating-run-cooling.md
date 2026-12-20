# A cap of three makes integer cooling an exact alternating-run test

[Actual full Euler windows can stay hot](erdos-gilbreath-full-euler-prime-windows-can-stay-hot.md) without a height constraint. With positive half-gaps in {1,2,3}, the sharp situation is different: every full eight-lane, 32-label Euler shadow cools in at most **eight** differences, and this is sharp. The proof works at every even lane width n with a complement-invariant coarse read. It separates the named parity constraint from the extra magnitude constraint.

## Exact rule for any fixed parity tape

Let h_i be the initial half-gaps, p_i=h_i mod 2, and on odd sites let z_i=(h_i−1)/2, so z_i chooses 1 or 3. Every first-row value is in {0,1,2}, and stays in that alphabet. Its parity is the adjacent XOR of p. A 2 occurs in the first row exactly over adjacent odd original half-gaps with unequal z (the only other original value is 2).

For every t≥1, a depth-t cell can be a 2 **only if all t+1 initial half-gaps in its cone are odd**. On an all-odd cone its 2-indicator is precisely

    XOR_{j=0}^t (C(t,j) mod 2) z_(i+j).

Induct on t. A 2 in a later row requires one parent to be 2 and the other to be 0, hence both parents have even parity. By induction the hot parent has an all-odd cone of t sites. The other parent shares t−1 sites of that cone; over t ones its parity (an order t−1 Pascal difference) would be zero, and the coefficient of the one new endpoint is 1. Thus its actual parity is even only if that new endpoint is also odd. Conversely on the all-odd cone, the first row is twice the adjacent XOR of z and every later row just takes adjacent XOR after dividing by two. The Pascal formula follows. In particular, any all-odd cone can be made hot by changing just its endpoint lift from 1 to 3.

If a parity tape has at least one even and its longest odd run has length R, the worst possible cooling depth over cap-three lifts is exactly max(1,R). After that many differences no cone can be hot; for R≥2 choose a lift making a depth-(R−1) cone hot. For R≤1 the first difference is binary and some lift is nonbinary at depth zero.

## What an Euler walk prohibits

An odd run of length n+1 in the half-gaps is an alternating run of length n+2 in the underlying prime-residue signs. Its first two observation sites have complementary n-bit states; any complement-invariant coarse read agrees on them. Their lag-n endpoint XOR bits also agree (both are zero since n is even). Thus they are the very same named label. Both start sites are within the observed window if the entire odd run is in its supporting tape. No-repeat coverage therefore forces R≤n, hence the cap-three cooling bound n.

For width eight, the [actual full window](erdos-gilbreath-full-euler-prime-windows-can-stay-hot.md) starting at 75,340,487 already has R=8. Its cap-three lift with a single 3 placed at the endpoint of a maximal run is hot at depth seven and cold at depth eight. That lift is synthetic; the actual prime gaps in the original window exceed the cap. Among the **1,048,576** full 40-bit tapes, the numbers by R from 2 through 8 are
```
28924, 211508, 305328, 234080, 131776, 5888, 131072.
```
This census follows by starting the standard [32-label DFS](littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) from each of the 256 physical eight-bit words and choosing a new bit at each step via the chosen endpoint XOR. Carry the previous bit and the current and maximum alternation lengths. Unlike the proof of the depth bound, this census is specific to the eight-lane label map.
