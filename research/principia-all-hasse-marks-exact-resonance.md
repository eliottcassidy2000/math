# The exact resonance threshold with any number of Hasse marks

In [Principia's public 81/64 signed carry model](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), compare sums of q length-L signed words on each side. Require the digit-difference polynomial to have its first r Hasse derivatives (orders 0 through r−1) vanish at 1. Over all L, the first moment q at which modular equality mod 81^L fails to imply integer equality is exactly

    ceil((17^(r+1)+64)/2), for every r≥0.

The first four thresholds are 41,177,2489,41793. This extends the [two-mark threshold](https://github.com/eliottcassidy2000/math/blob/4948a70d0d6194b1ec282bcc1a02eacdca20ffe1/research/principia-carry-two-digit-marks-first-collision-2489.md), using the first-crossing test from [Shannon's exact carry states](https://github.com/eliottcassidy2000/math/blob/e3ffa746fac27fe8b8a2a5f03f6cd4746300d55d/research/shannon-principia-zero-trace-all-order-integer-moment-transfer.md). No shortest-length or pinned-phase claim is made.

For the lower bound write the digit polynomial as (64−81z)U(z)−81b, where b is the terminal carry and U records the interior states, in the index order starting at zero. If (z−1)^r divides the digit polynomial, evaluating at 64/81 and clearing denominators prime to 17 gives 17^r|b. A modular-only collision has b nonzero. The first backward crossing of |carry|=17^r, from the side of the word with boundary zero, costs at least 81·17^r−64(17^r−1)=17^(r+1)+64. Each digit difference has magnitude at most 2q.

For existence set b=17^r. At z=1+u the required truncated jet for U is

    U(1+u) ≡ −(81b/17) Σ_{j=0}^{r−1} (−81u/17)^j mod u^r.

Every target coefficient is integer. Start the list of interior states with b−1,b−2,…,1,0; its digits cost at most 17b+64. For r=0 one can simply take the single digit −81. For r≥1 correct the jet one order at a time, appending disjoint unit-pulse packets after the ramp, leaving at least one zero state between all pulses and between the ramp and packets. At order j≥1 use either of the packets

    z^M ∏_{k=1}^j (z^(a^k)−1), for a=2 or 3,

or its negative. All subset sums of the a^k are distinct and differ by at least two; hence the packet has isolated coefficients ±1. It vanishes to order j at 1, and the coefficient at order j equals ∏a^k, unchanged by shifting M. The two available coefficients are coprime powers of 2 and 3. Bézout therefore corrects any integer discrepancy at order j with finitely many translated signed packets, retaining all lower-order marks. At j=0 use isolated monomials ±z^M. The new portions have digit differences of magnitude at most 81, so do not increase the ramp's cost. End with the zero right boundary. At the stated q all digit differences can be represented independently by differences of two q-tuples of signed digits, which gives actual words and proves sharpness.

The [tournament cube packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md) suggests retaining the whole parity cube rather than pruning its cancelling terms: all subset sums are used here. The [four-probe tetrahedron](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/four_probe_tetrahedron_absorption_radix_carry_20261208.md) motivates keeping the two radix lifts separate: coprime leading corrections are what make integrality exact. The [223/233 source sections](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_prime_partition_223_20261007.md) emphasize retaining the whole source-to-output relation: here the bounded pulse witness is converted back into actual signed digit tuples, rather than asserting that a formal jet solution is admissible. These are transferable construction choices, not identifications of the underlying objects.
