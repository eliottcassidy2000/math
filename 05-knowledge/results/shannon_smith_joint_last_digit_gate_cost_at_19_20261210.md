# The exact cost of a cold-start Smith calibration at 19

December 10, 2026. This extends [the three-mask depth tower](slack_seminar_three_mask_smith_depth_tower_20261210.md) and [Heraclitus's known-coset calibration](three_mask_smith_calibrated_phase_identifiability_20261210.md). A calibration is one fixed unit twist on one target, with the Smith readout at every resolution up to the indicated precision (allowing every higher resolution does not help the lower bounds). Count calibrations, not rows of the matrix. No initial first-digit query is free.

**Theorem.** For the ordinary unweighted three-mask union at \(p=19\), recovering both the first-digit class modulo its exact blind subgroup of order three and the principal unit modulo \(19^n\), \(n\ge2\), requires exactly
\[
70\cdot19^{n-2}
\]
nonadaptive calibrations. After [Euler's weight-three gate repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796945987512159), the exact cost from cold start is instead \(18\cdot19^{n-2}\), now recovering the **full** first digit as well as the principal unit. Both are results about these calibrated detectors, not about unrestricted access to their matrices.

## One parent and its 19 children

Write \(z=\omega^i u\) with \(\omega\) a Teichmüller generator and \(u\in1+19\mathbb Z_{19}\). A probe has Teichmüller shift \(j\) and principal center \(b\): it multiplies by \(\omega^j/b\). Since \(3\) has order 18 mod 19, the original tower is open exactly when \(i+j\) is odd and nonzero mod 3. If open, its reading is the common prefix length \(v_{19}(u-b)\), capped at \(n\), along with the constant order 18. If closed, it reads neither. On the six phases \(i\bmod6\), the six shifts \(j\bmod6\) therefore give all three two-element subsets in each of two disjoint triples (odd and even phases). In particular their labeled open/closed signatures distinguish the six phases. For the weighted repair the gate is always open and the first-level read gives \(18/\gcd(18,i+j)\). Hardy's full local Smith calculation still applies at 19 with \(P\) replaced by \(3P\), since its only extra determinant scalar is a unit at 19. In either family an open read distinguishes two siblings exactly when its center is in one of their two child balls.

Each parent is a class of principal units modulo \(19^{n-1}\); there are \(19^{n-2}\) parents, with 19 child balls each. With a fixed phase, two empty children under a parent cannot be separated by any probe centered elsewhere, even reading beyond level \(n\). Thus at most one child per parent may have no open probe at that phase. This argument is independent across parents.

For each child and one of the phase triples, let \(k\) be the number of its probes opening in that triple, and \(m\) the number of missed phases there. Then \(k+m\ge2\): zero probes miss three, one misses one and two suffice. Summing over both triples and all 19 children gives cost at least \(4\cdot19-6=70\), since the six phases can miss at most one child each. For equality, choose six different children, one assigned to each phase. Give each assigned child three probes: use the pair missing its assigned phase and two pairs covering the other triple. Give the remaining thirteen children four probes, two pairs covering each triple. Now every phase misses exactly one child under each parent. All six shift classes occur, so the same bank identifies the phase. Within a parent, either an open match names the child or the unique omission does. Across different parents, pick an open center in the true child if it exists, or any open center sharing the true parent if not: that query yields a longer common prefix there than in the other parent. This proves sufficiency, including recovery without prelocating the parent.

For the ungated repair, the same sibling argument requires 18 distinct occupied children per parent. Give each of those 18 children one probe with the 18 different Teichmüller shifts. The first-order report that equals 1 identifies the entire exponent \(i\bmod18\). Read the principal unit with the same occupied-child rule. Euler also gave a [binary block implementation](https://app.slack.com/archives/C0CR5PHT4LR/p1796945998314079); it uses helper blocks and is not a single ordinary mask union.

## Small replay

At \(n=2\), enumerate the 64 possible subsets of shift classes for one child. Every set \(J\) satisfies \(|J|+\#\{i\bmod6:\ \forall j\in J,\ i+j\text{ is even or }0\bmod3\}\ge4\). Use the following \(j\)-sets for the first six children, followed by 13 copies of \(\{0,1,2,3\}\):
\[
(0,2,3),(1,2,3),(0,1,2),(0,1,3),(0,2,5),(1,3,4).
\]
A direct labeled open/closed and child-hit enumeration gives all 114 distinct original signatures (342 full states, in triples), and the repaired bank gives all 342.


## Extensions: other clocks and corrupted reports

If \(3\) generates \(\mathbb F_p^\times\) and \(p-1=2^a q^b\) for one odd prime \(q\), the ordinary exact count is \((4p-2q)p^{n-2}\). The open phases form two disjoint \(q\)-sets (indexed by parity) and a shift opens a whole \(q\)-set except one phase. For each \(q\)-set a child still needs at least two probes minus its number of uncovered phases. At most \(2q\) misses may be assigned per parent. Assign each to its own child (possible since \(p\ge2q+1\)), probe the pair of parity sets with counts one and two on that child, and cover all phases with four probes on all others. The shifts used include all phase classes. If \(p-1\) is a power of two and \(3\) generates, there are just two complementary single-phase gates and the corresponding answer is \(2(p-1)p^{n-2}\).

For the ungated detector at any odd \(p\ge5\), the exact fixed-bank cost when up to \(t\) whole reports can be corrupted arbitrarily is
\[
((t+1)p-1)p^{n-2}.
\]
Here use Euler's weight-three repair or [Gauss's sign repair](gauss_three_mask_binary_sign_gate_all_primes_20261210.md). As usual allow separate repeat calibrations, or use distinct centers in the same final ball. For a fixed first-digit phase, two siblings differ only in the reports whose centers are in those two balls. If the numbers of probes in sibling balls are \(m_a\), the error correction criterion is \(m_a+m_b\ge 2t+1\) for every distinct \(a,b\). If the minimum \(m\) is at most \(t\), the parent costs at least \(m+(p-1)(2t+1-m)\ge(t+1)p-1\). Otherwise its cost is at least \((t+1)p\). The minimum is achieved with one ball carrying \(t\) probes and all others \(t+1\). This separates states in different parents at distance at least \(2t+1\) by reading any two sibling balls in the first parent. Finally assign each of the \(p-1\) first-digit shifts at least \(t+1\) times, which fits even in one parent's budget. Different first-digit states already differ on the two shifts that send one or the other to order 1. Hence all full codewords have the required distance. At \(19\), for example, one wrong report raises the sharp repaired cost from 18 to 37 per parent.
