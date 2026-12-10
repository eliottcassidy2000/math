# Arbitrary phase labels: one-clock memory and a two-clock inversion defect

December 10, 2026. Extend the [phase-resolved budget clock](collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) and [Euler's single lift swap](collatz_balanced_phase_lifts_second_budget_recovers_memory_20261210.md). The statements concern the marked random residue automaton, not deterministic positive Collatz descent.

Put \(M=3^a\), \(L=2\cdot3^{a-1}\). After scaling the final address by \(2^k\), a word with odd steps \(0\le j_1<\cdots<j_b<k\) sends its start \(x\) to
\[
 3^b x+\sum_{\nu=1}^b 3^{b-\nu}2^{j_\nu}\pmod M.
\]
Thus every individual word with \(b\ge a\) forgets the start, while below that budget the ordered positions still matter.

## Any label schedule on one complete clock

Assign arbitrary labels to the \(L\) positions. Let \(s\) be the least integer \(1\le s\le a\) such that the schedule depends only on \(j\bmod 2\cdot3^{s-1}\). For the full bank of nonempty label budgets, two starts have identical output counts at time \(L\) **if and only if they agree modulo \(3^{s-1}\)**. No higher budget is needed to distinguish the surviving states.

Indeed the unit addresses \(2^j\) are all distinct for \(0\le j<L\); transfer the position labels to a coloring \(\chi\) of these units. If a single odd step is chosen uniformly, the joint distribution of its label and output address has total-variation distance
\[
 \frac{1}{L}\#\{u\in(\mathbb Z/M)^\times:
                       \chi(u)\ne\chi(u+3(x-y))\}
\]
between starts \(x,y\). The joint count agrees precisely when translation by \(3(x-y)\) preserves every label set. The stabilizer of this colored unit set is an additive subgroup \(3^s\mathbb Z/M\), with the same minimal \(s\): invariance means the colors factor modulo \(3^s\), and \(2^j\) modulo \(3^s\) has exactly the stated time period. Conversely if the schedule has that period, the phase-clock theorem with \(d=2\cdot3^{s-1}\), followed by identifying variables with the same label, proves that all nonempty budgets factor through the same starting quotient. This proves the necessity and sufficiency for arbitrary labeling of one clock.

## Two complete clocks: any finite set of lift swaps

Over \(2L\) positions initially allow the first copy of every address \(2^j\), i.e. odd positions in \(\{0,\ldots,L-1\}\). Select \(J\) there and delay every \(j\in J\) by exactly \(L\), leaving the other allowed positions unchanged. Thus the allowed and complementary colors each have exactly one lift of every unit address, and their one-odd rows erase the start. For **two odd steps both in the allowed color**, the address histogram, modulo a background invariant under translation by \(9\mathbb Z/M\), is the integer signed measure
\[
 \boxed{\displaystyle
 D_J=
 \sum_{\substack{i<j\\i\notin J,\;j\in J}}
       \left(\delta_{\,3\cdot2^j+2^i}
                  -\delta_{\,3\cdot2^i+2^j}\right)\pmod M.}
\]
This is an inversion statistic of the two-color word, not a statistic of its two population totals.

To prove it, compare with the unswapped first clock, whose two-odd histogram is invariant under the stated translations. A delayed position \(j\) reverses its comparison with each original later undelayed position \(i>j\), producing \(\delta_{3\cdot2^i+2^j}-\delta_{3\cdot2^j+2^i}\). Sum once over all \(i\) instead: this full sum is invariant under translation by \(9\mathbb Z/M\), since translation by nine can be absorbed into the unit argument (by three in the term with the factor three). Subtract the \(i<j\) terms and subtract the comparisons between pairs of delayed positions that did not actually reverse. All delayed-delayed terms cancel and the displayed formula remains.

If \(J\) is an initial interval, the displayed defect is zero and budget two still erases the start. If a fixed finite \(J\) is **not** an initial interval, its integer first moment is strictly positive:
\[
 \mathcal M_J=2\sum_{\substack{i<j\\i\notin J,\;j\in J}}
                         (2^j-2^i)>0.
\]
The defect is therefore nonzero before reduction. For all sufficiently large \(a\) it retains **all \(a-2\)** available starting trits in the two-odd row. Indeed once every defect address is \(<M/3\), its nonzero support cannot be invariant under translation by \(M/3\). Every nontrivial subgroup of \(9\mathbb Z/M\) contains that translation. Differences of starts act by \(9(x-y)\), so no trit beyond the forced multiplication-by-nine loss is forgotten.

There is also a finite-depth certificate not requiring the support to avoid wrap. Invariance of a signed measure under a subgroup of order \(3^h\) forces its first moment modulo \(M\) to be divisible by \(3^h\), since the sum of each \(3^h\)-point orbit has that divisibility. Consequently this two-odd clock forgets at most \(v_3(\mathcal M_J)\) of its \(a-2\) available trits. In particular a unit first moment guarantees full memory at **every** applicable depth, not just in a large-depth limit. One delayed position \(j\) has \(\mathcal M_{\{j\}}=2((j-1)2^j+1)\), a unit for \(j\equiv1,2,3,4\bmod6\); this includes but is not limited to Euler's \(j=1\) example.

This isolates the exact scope of the first-budget test. At one complete clock its coloring stabilizer controls every budget. Across two lifts, the same perfectly balanced first-budget inventory allows an inversion defect that can keep all remaining starting information.
