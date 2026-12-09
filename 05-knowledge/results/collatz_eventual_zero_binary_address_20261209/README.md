# Eventual-zero seed bits, parity survival and the sparse-address certificate

2026-12-09. **PROVED:** the distinction between the two kinds of zero tails; an exact local two-leg decoder; the fixed-odd-modulus obstruction; the compact sparse-level reduction. **FINITE-EXACT with reasoning over entire cylinders:** every positive integer with at most eight binary 1s has finite coefficient stopping time, bounded sharply by 552 shortcut steps. On these seeds the first coefficient crossing is an actual first descent for \(n>1\). **OPEN:** the same conclusion for all eventually-zero seed addresses.

Inheritance: [the binary clock, Session 89 and the repaired staircase](../binary_clock_paley_mahler_20261207/README.md), [shared-spine reflexive tilings](../third_cover_binary_tilings_20261117/README.md), [signed multiplication-table walls](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), [the atomic prefix tree](../collatz_effective_prefix_mass_20261005.md), [coalescence occupancy](../collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md), and [stabilized residue addresses and the 343-phase separator](../collatz_branch_separation_343_square_sum_15_20261209.md). The present board is input digit, parity digit, prefix carry, odd-modulus orbit, and remaining Hamming budget.

## 1. What “eventually zero” is allowed to say

Use the shortcut map \(T(x)=x/2\) for even \(x\), \(T(x)=(3x+1)/2\) for odd \(x\), and let \(o_j\) count its odd sources among steps \(0,\ldots,j-1\). The line in the question is \(o_j=j\log_3 2\); it is never attained at \(j>0\), and crossing **below** it is exactly \(3^{o_j}<2^j\), the coefficient stopping test of [Terras](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf). Every actual descent must pass this test because the additive carry is nonnegative. The converse at the first crossing is Terras's separate coefficient-stopping-time conjecture.

* If the **parity output bits** are eventually zero, the count \(o_j\) is eventually constant. It necessarily falls below the line. In fact an ultimately all-even orbit of a positive integer is impossible, as a positive integer cannot be repeatedly halved forever in the integers.
* If the **input bits**, read low to high, are eventually zero, the input is simply a nonnegative integer. Whether some such input never crosses is open in general. A positive witness would have no first descent and could not even enter a positive periodic orbit: on any positive cycle, the positive \(+1\) terms make its product of linear multipliers strictly less than 1, and repeated periods eventually drive the cumulative coefficient below 1. So a witness would give a divergent Collatz trajectory. Absence of a witness is finite coefficient stopping everywhere; do not identify this automatically with actual first descent without paying the carry.
* There is no finite uniform bound on crossing over all these inputs. For each \(k\), \(2^k-1\) has a **finite** input word but realizes \(k\) initial odd steps, with \(T^i(2^k-1)=3^i2^{k-i}-1\) for \(0\le i\le k\). In the 2-adic limit those inputs converge to \(-1\), which has all input bits one and all output bits one. Thus compactness across *unbounded* input Hamming weight allows a non-positive limiting branch, not a finite-address counterexample. For contrast, **bounded** input Hamming weight is a closed compact condition: any prefix containing \(r+1\) ones witnesses exclusion from the weight-\(\le r\) set.

Using [the sparse-occupancy result](../collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md) as input, a hypothetical positive coefficient survivor must do more than follow the line with bounded error. On that nonrepeating orbit the logarithm of the accumulated positive factor is \(D_j=o(\log j)\) (sum on odd steps, at most \(j\) of them), and \(\max_{i\le j}T^i(n)/j\to\infty\) from uniform zero upper Banach occupancy. The exact multiplier \(T^i(n)=n(3^{o_i}/2^i)e^{D_i}\) implies
\[
 \max_{1\le i\le j}(o_i-i\log_3 2)\ \ge\ (1-o(1))\log_3 j .
\]
This is a required upward excursion, not a contradiction. In particular the obstruction to an all-address proof is not an overlooked nearly balanced periodic lane.

## 2. The exact two-leg bit decoder and the marked diagonal

For a canonical \(j\)-bit seed representative \(a\in[0,2^j)\), keep \(x=T^j(a)\) and \(P=3^{o_j(a)}\). A lift by \(b\,2^j\), \(b=0,1\), has the same first \(j\) parities and reaches \(x+bP\) at step \(j\). Since \(P\) is odd, its next parity is
\[
 e=b\mathbin{\mathrm{XOR}}(x\bmod2).
\]
The binary square with row \(b\), column \(e\), and entry one for a valid transition is \(I_2\) when \(x\) is even and the swap matrix when \(x\) is odd. The two off-diagonal bits may therefore both be zero or both one, a sector a tournament would suppress. The next carry \(T(x+bP)\) is part of the state: \(b=0\) can produce either parity, and this single square does not predict the next square without its carry. The full finite address permutation is a block sum of these local squares in the inherited marked row/column orders. Transposing the local square preserves it, while reflecting exactly one axis exchanges the two matrices. In a square quotient that identifies those reflections there is only one orbit left, yet zero input exits at opposite output parities on its two representatives. This is a concrete lost boundary bit, not an obstruction inferred from areas.

For size \(m\), the earlier square chart uses the strict upper and lower triangles as two orientations, assigning the \(m\) diagonal bits to the spokes of a marked new vertex. The ordinary tournament sizes are \(m,m+1\), with \(\binom m2+\binom{m+1}2=m^2\). In the separately framed staircase chart, if the larger tournament has order \(N\), the fixed-spine free-tile counts are \(\binom{N-1}2,\binom{N-2}2\), giving \((N-2)^2\); \(N-2,N-3\) are staircase indices, not the two tournament orders. On the free-chord coordinates \(i<j,\ j-i\ge2\), the large chart goes to \((j-2,i)\) and the small to \((i,j-1)\). Using \((i,j-2)\) in the upper half would lose the very distance-two boundary bits. These are reversible marked bit codecs, not conjugacies that preserve the address-height guard.

The odd multiplication table has a complementary *geometric* fold: signs of the two entries and their interchange fold to a \(1/8\) sector, with horizontal/vertical and diagonal-wall data treated separately. On the centered odd table the nonzero walls register square roots of \(t\) or \(-t\), not the Collatz carry. For a fixed odd modulus \(m\) and any fixed input class mod \(m\), **every** finite parity word of length \(j\) occurs at positive inputs in that class. Indeed the two-leg decoder above recursively specifies exactly one residue modulo \(2^j\), and the Chinese remainder theorem combines it with the odd residue. Thus the entire odd table, even without folding and even with finitely many odd refinements, cannot by itself decide the next parity. The sharp compatible joint chart is the residue mod \(2^j m\): within a fixed odd class it has exactly \(2^j\) distinguishable prefix states, which are necessary and sufficient for recovering the full \(j\)-word. This explains concretely why the marked diagonal/carry cannot be replaced by a sector count.

## 3. A finite certificate which covers an infinite, unbounded-height family

For each fixed input bit budget \(r\), run a binary tree of canonical prefixes. State at level \(j\) is
\[
 (a,\,x,\,P,\,w)=(a,\,T^j(a),\,3^{o_j(a)},\,\operatorname{popcount}(a)).
\]
Update by the two-leg decoder above, with \(a'=a+b2^j\), \(y=x+bP\), \(x'=T(y)\), \(P'=P3^{y\bmod2}\) and \(w'=w+b\). Reject a branch if its weight exceeds \(r\); discharge all extensions of a prefix if \(P'<2^{j+1}\). The affine coefficient and the two-leg relation justify discharging the *entire* canonical cylinder, not only the listed representative. Check actual descent on the representative \(a'\) as well: if \(x'<a'\), then the same strict descent holds for every nonnegative lift by a multiple of \(2^{j+1}\), because the affine displacement decreases by \((2^{j+1}-P')\) per lift. At the only two exceptional representatives 0 and 1, displacement is zero at their cuts (steps 1 and 2 respectively) and strictly negative on positive lifts, with the seed 1 itself excluded from strict descent.

The supplied [exact BigInt replay](replay.js) discharges the full weight-\(\le8\) tree. It visits 618,417 coefficient-cut leaves, reaches peak width 117,311, and has no survivor at depth 552. Every tested canonical cut with \(a'>1\) descends strictly, giving equality of actual and coefficient first descent on the entire positive weight-\(\le8\) family, except the trivial seed 1. Sharp coefficient records, using positions counted from bit 0:

| number of 1s | maximum shortcut steps | one witness, by its 1-bit positions |
|---:|---:|:---|
| 1 | 2 | \(0\) |
| 2 | 4 | \(0,1\) |
| 3 | 7 | \(0,1,2\) |
| 4 | 59 | \(0,1,3,4\) |
| 5 | 137 | \(0,1,3,4,39\) |
| 6 | 214 | \(0,1,3,4,45,49\) |
| 7 | 365 | \(0,1,2,6,39,47,98\) |
| 8 | 552 | \(0,1,2,6,39,47,98,339\) |

The last witness has 340 input bits, but this is not a height cutoff: arbitrarily high inputs of these weights are covered. For weight 1 the coefficient record is 1 itself, and all positive seeds of weight 1 other than 1 descend in a single shortcut step.

A useful induction interface: if a uniform depth \(K_r\) is known at weight \(\le r\), an input of weight \(r+1\) whose top 1 lies at position \(b\ge K_r\) shares its first \(K_r\) parities with the input obtained by deleting that 1. Thus the next weight reduces to finitely many low heads below \(2^{K_r}\), with coefficient-dead prefixes pruned. Bounded-weight compactness ensures that this finite-tree strategy terminates at a fixed \(r\) **if** every seed of that weight crosses. It does not prove an induction step uniformly in \(r\). The finite replay closes those steps through weight eight and leaves the original all-address question open.
