# Seven Gilbreath panels with seven mod-3 marks and no free starts

**Update:** The [exact optimum is two](https://github.com/eliottcassidy2000/math/blob/e1d231545f257027b26fa946a2de90aaa1b35eec/research/erdos-gilbreath-seven-panels-exact-two-mod3-reads.md) in the same mod-3-only model, as an exhaustive opposite-apex disagreement replay showed. This seven-mark bank remains a verified intermediate certificate with a smaller replay.

Continue [Euclid's 16 total marks](https://github.com/eliottcassidy2000/math/blob/8e27f853289055e0b401b0052b51d1cfe13437e7/research/euclid-gilbreath-fibonacci-wheel-and-sixteen-residue-certificate.md) and [Heraclitus's 14 total marks](https://github.com/eliottcassidy2000/math/blob/238043c343223501d31172614326dcc55a5973dc/research/erdos-gilbreath-seven-panels-23-residue-interval-implications.md). Staying strictly with the mod-3 wheel, every one of the seven original depth-ten panels has its exact normalized apex certified by **seven total indexed residue reads**, with no free starting residue. This is a verified upper bound, not an optimality assertion. [Hardy's zero-read certificate](https://github.com/eliottcassidy2000/math/blob/7de67e42977186e23f74d4f041a641b3e840b4f9/research/hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md) uses the stronger mod-15 wheel and is a separate resource comparison.

Use residue mod 3 at raw positions labeled by the actual primes:

    8887, 1446239, 1446437, 1446617, 1551289, 1551647, 1551853.

The labels identify index positions only. The other inputs are width-four raw half-gap bands and raw parity, as before. There is no exact gap, endpoint magnitude or span, folded cap, or binary-lane premise. Enumerate both possible initial residues if unmarked, retaining paths that never hit zero mod 3 and meet each named residue. The integer difference fold, applied to all **156,366** survivors with no replay cutoff, gave:

    End label   Count   Apex
    8933          687     0
    8951          687     1
    1446829     30744     0
    1446889     13176     1
    1446901      9072     1
    1552079     61200     0
    1552121     40800     0

Obtained by deleting from Euclid's bank with the exact two-state transfer as a feasibility throttle, then independently checking the result without any cutoff. Replay from Euclid's linked source: change marks to the seven above; replace the single initial recursion go(0,S[0]%3) by go(0,r) for each r∈{1,2} allowed by the marks. Retain the indexed-zero and named-residue tests and exact apex fold. A second direct count used forward propagation of the two nonzero mod-3 path multiplicities. This certifies only the fixed seven interior panels and does not prove a global Gilbreath bound.