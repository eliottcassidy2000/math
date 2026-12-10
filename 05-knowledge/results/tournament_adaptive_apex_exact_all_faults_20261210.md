# Exact adaptive apex budget for every number of arbitrary faults

2026-12-10. Combine [Euler's tailored certificates](https://app.slack.com/archives/C0CR5PHT4LR/p1796913518767309) and [persistent approvals](https://app.slack.com/archives/C0CR5PHT4LR/p1796913545925819) with the [tree-aware lower bound](tournament_adaptive_one_fault_exact_tree_budget_20261210.md). Independently of [Euler’s simultaneous closing argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796913594220709) and [quotient repair clarification](https://app.slack.com/archives/C0CR5PHT4LR/p1796913612833409), two changes make the bounds meet: repair even a three-row contradiction in two reports, and count disagreements with the **live** bank in the last step.

**Theorem.** For a fixed old labeled cyclic-triple deck on n≥2 vertices, let b be its noiseless adaptive apex number (\(\max(1,\lceil\log_2\max(1,s)\rceil)\) in the module description). With at most e arbitrary corrupted whole apex reports and u known erasures, its adaptive worst-case optimum is exactly
\[
                                b+2e+u .
\]
In particular the universal value is \(\lceil\log_2 n\rceil+2e+u\). This is for the marked cyclic-triple channel, not scalar Hamiltonian counts or unaided orientation recovery.

## Live rows, approvals, and charged failures

Maintain one live report per row of a tree-aware noiseless bank of size b. If truthful, those rows identify a unique tournament within the old deck. A consistent live bank therefore has exactly one candidate T. Use Euler's one-report certificate for T: in each linear quotient alternate contacts along consecutive runs of singleton children in T's order, and ensure that every nonsingleton module is mixed. This is possible from the bottom up. A change of a linear order must invert some adjacent pair of T; it has a readable cross-child pair either by alternation or by a mixed child. A prime converse is visible somewhere in its mixed module. Thus a report agreeing fully with this certificate approves exactly one candidate, T. Keep all such positive approvals permanently.

A charged failure means a set of one or two retired reports of which at least one is false in **every** feasible world. Charge at most once from such a set; insist that all charged sets be disjoint and disjoint from the live reports and approvals. Let r be the number of charges, \(q=e-r\), \(P\) the total number of approvals, and \(c(U)\) the number naming U. Every feasible tournament U must satisfy
\[
                   P-c(U)+\ell(U)\le q,
\]
where \(\ell(U)\) is the number of current live rows disagreeing with U. These are three disjoint costs: charged failures, approvals of someone else, and live discrepancies. In particular \(c(U)>q\) certifies U outright even if it is not currently live, since its approvals would otherwise exceed the remaining fault budget.

## Every failed round costs at most two attempts per charge

If the live bank is consistent, ask the tailored certificate once. An agreement adds one approval. If it disagrees on an arc, pick a live report reading the same linear child-pair comparison or prime quotient sign. The bank might have observed a different concrete arc at that node; the quotient relation still forces agreement. The new audit and that live report imply opposite choices, so retire both as one charged set and replace the live row. This costs at most two new reports, including the audit. A malformed audit may be charged alone.

If the live bank is inconsistent, the elementary witnesses from the tree-aware one-fault proof use one, two, or three live reports. A malformed live report may be replaced and charged by itself. Two contradictory rows may both be replaced, charging one. The remaining case is a 3-cycle of asserted comparisons in a linear quotient, with three distinct witness rows. Each comparison has two concrete old endpoints opposite in its recorded apex. Ask one new apex that reads the concrete arcs for **two** of those comparisons: the two distinct edges admit a simultaneous binary cut, whether or not they share an endpoint. If the audit contradicts one, retire it with that old row and replace the row. If the audit agrees with both, retire it with the **third** old witness and replace that row: if both retired reports were honest the three arcs in the quotient would be impossible. Again at most two attempts per charge. If the audit is malformed, charge it alone. Approvals are never used as retired reports anywhere.

## The last unit of budget

Start with b nonerased live reports. After ordinary whole rounds the number of additional reports is at most \(2r+P\). At every round boundary discard hypothetical worlds failing the displayed cost test, and stop if only one remains or any \(c(U)>q\). There is always a true feasible world.

If \(P\ge2q\), stop without a probe: a world not matching the live bank must have \(c(U)\ge P-q+1>q\), which already certifies it. If none has that many, all feasible worlds match the live bank and it has at most one such world. Now suppose \(P=2q-1\), the only point at which a two-attempt repair could overshoot the bound. If the live bank is inconsistent, \(\ell(U)\ge1\) for all U, so a feasible world needs \(c(U)\ge q\). There is at most one such world since \(P<2q\). If the live bank is consistent with T, at most one nonlive rival U can satisfy \(c(U)\ge q\). If there is no rival, accept T. If both T and U remain feasible, their counts must be \(c(T)=q-1,\ c(U)=q\), and U differs with at least one live report. Therefore both sit exactly at the remaining fault budget, and the next nonerased report **must be truthful in either world**. Ask any apex separating them on one differing arc and finish in one attempt.

Below that boundary, one approval or one charge increases \(2r+P\) by at most two and cannot overshoot \(2e\). At the one-away boundary the previous paragraph finishes in at most one further nonerased attempt. Erasures just require at most u retries. This proves the upper bound. The old lower-bound adversary leaves an adjacent pair unresolved after b−1 truthful reports and plays two completions against the remaining fault budgets, so \(b+2e+u\) is necessary.
