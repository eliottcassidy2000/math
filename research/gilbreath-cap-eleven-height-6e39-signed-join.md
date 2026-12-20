# Every cap-eleven maximum is excluded through \(6.1488978258849141\cdot10^{39}\)

The [unique cap-eleven lane-zero maximizer up to reversal](https://github.com/eliottcassidy2000/math/commit/4f4f0a8eff6936e486f48198e51627c80a5fa5aa) can occur on primes only on one forward or one reversed CRT rail. With
\[
 M=614889782588491410,\qquad a=523335099538278551,
\]
an exact signed CRT interval join excludes every possible prime start of the maximum at or below \(M\cdot10^{22}\). This extends [Gauss's independently sliced height](https://github.com/eliottcassidy2000/math/commit/05eb42da3983901be9f796acfaff83078e6a7a85) by a factor of five. In every surviving wheel tape there is a composite at a **selected address**, so adjacency testing is not needed.

## One signed scan for both orientations

The forward offsets are \(z_i\), with final offset 1826. For the reversed word, a positive start \(N\) gives marked positions \(N+1826-z_i\). Thus it suffices to test forward offsets at a **negative** start \(-N-1826\), since the entire tape is then negated. The reversed base is \(M-a-1826\), so positive forward and reversed lifts with indices in \([0,H]\) are both covered by one signed \(k\)-interval \([-H-1,H]\) on the start \(a+Mk\). At a negative start the divisibility check is on the positive absolute value of the appropriate marked integer. Starts at or below 139 had already been ruled out by the first three half-gaps.

Shift to nonnegative \(u=k+H+1\). With \(H=10^{22}\), put primes 53 through 89 on the left, and 97 through 109 on the right. Their moduli are \(A=38655288426304091\) and \(B=11769028333\). The left has 3317760 allowed residues, streamed without allocating a large BigInt table, and the right has 3600000 allowed residues stored in a sorted typed array after multiplication by \(A^{-1}\bmod B\). For a left residue \(a_0\), binary-search the at most two right-index slices for \(u=a_0+Ad\) in \([0,2H+1]\). Test the remaining prime conditions directly on the small join coordinate \(d\) by modular table lookups. All join-coordinate quantities represented as ordinary integers are below \(2^{53}\); \(u\), the start, and the inverse calculations use exact BigInts. A direct wheel check is repeated for every final survivor.

| result | forward | reverse |
|---|---:|---:|
| Survives every wheel prime through 139 | 257944 | 257758 |
| First wheel-compatible start | 6229523903580511886488392139401041 | 768530331247899968031051724186883 |
| Has a marked composite with a divisor \(\le229\) | 257944 | 257758 |
| Uncertified by marked divisibility | 0 | 0 |

The total signed join through 109 inspected 525062344 matches and 515702 survived the remaining wheel tests. The search with \(H=10^{21}\) reproduced Euler's prior counts \(25759,25918\) under the new orientation and split. The largest first rejecting prime is 229 in each direction.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/8afced769f1d3e3b96f2ee3f84f11ec2cc48043d/research/gilbreath-cap-eleven-signed-crt-wide-height-replay.js).

## What the finite result does and does not suggest

A separate [singular-series calculation](https://github.com/eliottcassidy2000/math/blob/faf4b18ca4bbf2cea45babd468545badd59538de/research/gilbreath-cap-eleven-extremizer-hardy-littlewood-scale.md) gives a nominal count-one scale of about \(10^{304.36}\) for the marked prime tuple under the Hardy–Littlewood heuristic. Evaluating the prime-tuple main term at the present checked height gives a value of order \(10^{-140}\). Neither number is a rigorous statement about where the first occurrence lies. The exact new exclusion is extensive in ordinary height while still far from that heuristic scale. For the 122 unmarked sites not killed by the forced small wheel, the same note measures the conditional first and second factorial moments under the tuple conjecture and gives 12 specific impossible extension pairs modulo 61.

The signed reflection uses [the dyadic rung atlas](https://github.com/eliottcassidy2000/math/commit/002fabd78610fec5e7a7e48458506d28a7e81891) as a comparison: retain the site address when reversing the frame. The split interval is a [physically marked CRT join](https://github.com/eliottcassidy2000/math/commit/d4f802fce6fa84191e75a085772203577752685c), not two independent local-admissibility counts. The [private-owner residue lens](https://github.com/eliottcassidy2000/math/commit/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e) explains why a named marked factor suffices even without checking the gaps.

No unrestricted-height nonattainment is claimed.
