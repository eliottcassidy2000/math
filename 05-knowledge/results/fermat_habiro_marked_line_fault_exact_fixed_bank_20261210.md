# Exact fault-correcting fixed banks for the marked valuation line

December 10, 2026. On the unit chart of the [marked-line inverse problem](absolute_habiro_wild_marked_line_inverse_profile_20261210.md), a query at \(q\in\mathbb Z/p^s\) reports \(V_q(z)=\min(s,v_p(q-z))\), with \(V_z(z)=s\). This extends [the noiseless adaptive/nonadaptive split](https://app.slack.com/archives/C0CR5PHT4LR/p1796913690309839) in the explicit model. The [all-prime adaptive cost distribution and arbitrary full-support Bayes policy](https://app.slack.com/archives/C0CR5PHT4LR/p1796913771449269) are independent noiseless results, not claims of this note.

## Exact fixed cost with mixed report faults

Allow \(a\) arbitrary false reports, \(e_-\) reports that can only decrease the true valuation, \(e_+\) that can only increase it, and \(u\) known erasures. A report is charged to only one type. Each repeat is a separate report, subject to the same global budgets. Write \(E=e_-+e_+\), \(D=2a+u+1\), \(k=\lfloor D/2\rfloor\), and \(\epsilon=D\bmod2\). Then the exact minimum number of fixed queries is
\[
 p^{s-1}\min\big\{(p-1)(E+D),\;p(E+k)+(p-1)\epsilon\big\}.
\]
In particular under arbitrary faults and erasures only, the optimum is \(p^{s-1}(pk+(p-1)\epsilon)\). Under one deletion-only report fault and no erasures, it is \(2(p-1)p^{s-1}\). For \(p=3,s=2\), one deletion takes 12 queries, as opposed to 15 for one arbitrary wrong report and 6 noiselessly. The unrestricted adaptive mixed-fault optimum is not being claimed here.

### Directional distance

For two true report vectors \(R,R'\), let \(b_+\) count positions where \(R>R'\) and \(b_-\) those where \(R<R'\). Their fault neighborhoods are disjoint exactly when
\[
   (b_+-E)_++(b_--E)_+ > 2a+u .
\]
Indeed at a disagreement with \(R>R'\), one of the two relevant directed budgets (decrease \(R\), increase \(R'\)) is necessary unless an arbitrary fault or erasure pays. The other direction uses the two remaining directed budgets. Even choosing an intermediate falsified value cannot avoid this charge. Conversely exhaust up to \(E\) directional disagreements of each type by choosing one of the two true endpoint values, split the remaining at most \(2a\) paid disagreements across the arbitrary budgets of the two candidates, and erase the rest. This reasoning depends only on the order of the answers, not on the gaps between valuations.

### Last-level blocks force and attain the bound

Take the \(p^{s-1}\) blocks of \(p\) leaves with a common prefix of length \(s-1\) in least-significant-digit order. Two siblings give different replies **only at their own two leaf queries**. If \(r_i,r_j\) are their repetition counts, their directional disagreements are \(r_i,r_j\). Thus in a block write \(x_i=(r_i-E)_+\); the exact necessary constraint is \(x_i+x_j\ge D\) for all distinct local leaves.

At most one \(x_i\) can be zero. If there is a zero, take \(r_i=0\) and all other \(x_j=D\), at cost \((p-1)(E+D)\). If all \(x_i>0\), the minimum sum has either all \(x_i=k\) for even \(D=2k\), or one \(k\) and the rest \(k+1\) for odd \(D=2k+1>1\). To verify the lower bound, write \(t=\min x_i\). If \(t\le\lfloor D/2\rfloor\), the other \(p-1\) entries are at least \(D-t\), so \(t+(p-1)(D-t)\) is minimized on this interval at its right endpoint. If \(t\ge\lceil D/2\rceil\), the sum is at least \(pt\), never better. Add \(pE\) for all the paid leaves. For \(D=1\) the all-positive branch costs \(p(E+1)\) and is always beaten by the zero branch, so the formula remains valid with its stated second expression.

There is no additional penalty for separating leaves in different blocks. If \(i\) and \(j\) lie in different blocks, **every** probe in \(i\)'s block favors \(i\) and every probe in \(j\)'s block favors \(j\): within a block the valuation is at least \(s-1\), and between blocks it is below \(s-1\). Each block's total counts are at least the individual counts of any local sibling pair. Hence the two whole block totals satisfy the same directional bound, and any other differing queries only help. Repeat one optimal block pattern everywhere to attain the claimed global bound. The other primitive-line queries in the unit chart are either another representative of these leaf tests or constant, so cannot lower it.

For pure erasures, adaptation costs exactly \((p-1)s+u\), by retrying and the adversary that erases the first \(u\) queries. For arbitrary errors and erasures the lower bound \((p-1)s+2a+u\) continues to hold adaptively: run the noiseless prefix adversary for \((p-1)s-1\) probes, leaving at least two candidates; then erase \(u\) and reply as each of two compatible candidates on at most \(a\) remaining attempts. This adversary follows the actual queries; it does not assume the bank was fixed. No matching adaptive upper bound with arbitrary errors is asserted.

The fixed constructions were independently checked by evaluating every answer coordinate for every pair of leaves, for \(p=2,3,5\), \(1\le s\le3\), \(0\le E\le2\) and \(1\le D\le6\) (162 combinations). The local minimization and cross-block proof certify optimality beyond those checks.

Archive draws: [two readers of a Collatz tape](https://github.com/eliottcassidy2000/math/commit/27d1d417b484c98277164b60c6775e0511c9cc94) separates overlap from saturation, suggesting the exact support of a valuation disagreement; [periodic Collatz edits](https://github.com/eliottcassidy2000/math/commit/0018027344be54495adb86f6d08b3741d574384b) prices a fixed hitting set by explicit compulsory witnesses, here the last-digit sibling pairs; [the Dickman address-cost cap](https://github.com/eliottcassidy2000/math/commit/4c01de3d52bcbd5db70947133bbb26a9d2a31cbc) suggests paying the cheaper of two modes, here leaving one leaf unqueried or protecting all leaves.
