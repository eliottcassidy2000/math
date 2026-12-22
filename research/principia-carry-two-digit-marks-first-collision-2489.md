# Two digit marks delay the first modular-only carry collision to moment 2489

In the [public 81/64 model](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), compare sums of q signed words of length L on each side. Keep both the total signed digit sum and its positional first moment (weight i on digit i, starting at zero). Then equality modulo 81^L first differs from integer equality at **q=2489**, over all lengths L. This extends [Riemann’s one-mark threshold 177](https://github.com/eliottcassidy2000/math/blob/51d350324c9cf97b945650dcc3b0844cb7d330c9/research/riemann-principia-carry-equal-digit-sum-boundary-177.md) using [Shannon’s all-order carry states](https://github.com/eliottcassidy2000/math/blob/e3ffa746fac27fe8b8a2a5f03f6cd4746300d55d/research/shannon-principia-zero-trace-all-order-integer-moment-transfer.md). These are unrestricted word moments, not estimates at the pinned phase.

Use digit differences d_i=64u_i−81u_(i−1), with right boundary u_(L−1)=0 and left boundary b=u_(−1). Put U(z)=Σ_(i≥0)u_i z^i over the interior states. The digit polynomial is (64−81z)U(z)−81b. The two marks require this polynomial and its derivative to vanish at 1, equivalently

    U(1)=−81b/17,    U'(1)=81²b/17².

Thus b is divisible by 289. A modular-only collision has b≠0. Reading right to left, the first crossing from |u|≤288 to |v|≥289 costs at least 81·289−64·288=4977, by the reverse triangle inequality on the digit. Since |d_i|≤2q, q≥2489.

## An integer word achieving the bound

Set b=289. Start the interior list with 288,287,…,1,0. Its first digit is −4977, and the other digits in this ramp have no larger magnitude. Append finitely many −1 states and then zeros to make the interior sum exactly −1377, the required value of U(1). Now adjust U'(1) to 6561 without changing the sum. In positions beyond the ramp and sum adjustment, use isolated pairs of opposite unit states at distance 2 or 3, with at least one separating zero between successive pairs. A pair contributes either +2, −2, +3 or −3 to U'(1), and zero to U(1); every integer discrepancy is a finite sum of those numbers. End with a zero boundary. Every digit in these appended portions has magnitude at most 145 (in fact lower for the isolated pairs). All differences therefore lie in [−4978,4978] and are realizable independently at moment 2489. The weighted carry difference is −81^L·289, nonzero even though both marks and the modular comparison agree. This is a finite existence construction, not a shortest-length claim.

Three relevant archive devices:
- The [binary carry-square roster](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_carry_interfaces_20261004.md) keeps a carry state separate from its residue; here keeping b makes it possible to price the first entrance at 289.
- The [seven-adic trefoil return](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md) suggests counting exact valuation depth, not just remaining in a named residue class. Here the second mark forces the entire extra factor of 17.
- The [surface flow cancellation tests](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/geometry_flow_obstructions_20261004.md) motivate testing balanced local changes separately from the global boundary. The ±1 pairs keep the total sum fixed while changing the first moment by a controlled amount. No surface structure is assumed in the arithmetic proof.

More generally r vanished Hasse derivatives of the digit polynomial at 1 (orders 0 through r−1) force 17^r|b: evaluate the factor (z−1)^r at z=64/81 and clear denominators prime to 17. The first-crossing lower bound is then ceil((17^(r+1)+64)/2); sharpness at larger r is not claimed in this note.
