# Mixed 5/9 Collatz packets can merge at the exact height

This answers the exact-height question raised by the [literal middle-square test for swapped hops](https://github.com/eliottcassidy2000/math/blob/4fbef2bb3ea116af005be14208259e85853608bc/research/collatz-swapped-hops-same-endpoint-first-literal-witness.md). Use odd heights on sign \(s=±1\), hop \(x\mapsto(3x+s)/2^h\), and endpoint marks on \(4x+s\). The [mixed packet transfer and density](https://github.com/eliottcassidy2000/math/blob/d06385561973606b78949e6b9cdd1c6b3258bde4/research/heraclitus_collatz_joint_five_nine_mark_budget_20261216.md) do not distinguish the two interior schedules below.

## Two clocks shift while the exact height stays fixed

These two schedules of 23 shortcut steps carry the same edge marks \(5,U,9,9,5\), with \(U\) unmarked:
\[
 (2,13,3,3,2),\qquad (14,1,3,3,2).
\]
The difference is already erased after the first two hops, each prefix using exactly 15 shortcut steps. The numerator for two hops is \(9x+s(3+2^{h_1})\). Thus the two prefixes from \(x\) and \(x-1820s\) have exactly the same landing, since \(2^{14}-2^2=9\cdot1820\).

Direct integer witnesses (vertices are odd heights):
* Plus: \(35232881\to26424661\to9677\) and \(35231061\to6451\to9677\), then \(9677\to3629\to1361\to1021\).
* Minus: \(48653199\to36489899\to13363\) and \(48655019\to8909\to13363\), then \(13363\to5011\to1879\to1409\).

The total quotient marks and all later height reads agree, although the intermediate table squares differ. Adding any nonnegative multiple of \(5\cdot 2^{24}\) to both displayed seeds keeps the hop schedules and the marks by the dyadic and mod-5 constraints; the post-bridge mod-9 addresses are determined by the first two hops, independently of the mod-9 seeds. This gives infinitely many such pairs on both rails.

The reason 12 steps are moving is exact for this two-hop mechanism: keeping the first hop 5-marked requires its clock to remain 2 mod 4, and entering the first 9-mark through the bridge requires the bridge clock to remain 1 mod 6. For unequal schedules of the same total prefix time, their changes are opposite multiples of \(\operatorname{lcm}(4,6)=12\). Thus the least possible equal-total shifted prefix is 15 steps. The example uses the cheapest following run with two 9-marks, so the displayed total is 23. No claim here that 23 is globally minimal over *all* distinct schedules and run lengths.

## General exact criterion for named schedules

Let \(W,Z\) have equal hop count \(k\) and total shortcut duration \(H\), and define \(C_W=\sum_{i=0}^{k-1}3^{k-1-i}2^{H_i}\) for the prefix durations \(H_i\) (similarly \(C_Z\)). Equal landing forces and is algebraically equivalent to
\[
 x_Z-x_W=s(C_W-C_Z)/3^k .
\]
For unmarked starts, \(3^k\mid C_W-C_Z\) is sufficient to obtain infinitely many positive odd pairs: use the required parity cylinder of \(W\) with odd final height and shift the input by the displayed integer. Integrality of the final affine expression forces the entire named shortcut word to be legal: the first bad parity creates an odd numerator over 2, and later odd slope numerators can never remove that denominator. The common odd landing makes the terminal mark of the itinerary legal.

If both starts must have their 5-table mark, the shift must also vanish mod 5, so \(5\cdot3^k\mid C_W-C_Z\) is necessary. Given that divisibility, any further *named* residue marks can be tested by the finite odd-modulus automata at input residues separated by this shift; if there is a compatible input residue it gives infinitely many positive pairs by CRT with the parity cylinder. For exact agreement of the entire named mod-45 residue history, choose a shift already divisible by 45 and use hop clocks congruent mod 12. For instance, move 108 steps instead of 12 between the same first and bridge clocks; the shift is then divisible by 45 because \(2^{108}-1\) is divisible by \(5\cdot3^4\). This can hide the changed schedule even from all named mod-45 reads, but not from exact middle height.

These are two different starts that coalesce. They do not give two histories from one deterministic start or demonstrate a nonperiodic orbit.
