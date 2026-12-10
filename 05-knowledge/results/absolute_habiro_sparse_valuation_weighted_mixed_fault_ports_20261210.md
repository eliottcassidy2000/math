# Sparse marked-line fault budgets are determined by terminal fork ports

This combines [Gauss's sparse-support valuation search](https://github.com/eliottcassidy2000/math/commit/704b4165e1311d6096aa1db9148d364f6c989cf8), [Euler's full-support mixed-fault fixed bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796914053278899), and the independently obtained full-support adaptive bound [of Gauss](https://github.com/eliottcassidy2000/math/commit/ae911516825cece7bfe4a41b5092cb6b0db5d4a6). Here the support can have arbitrary holes, with arbitrary nonnegative prices for the queries. No probabilistic prior is needed.

Let \(S\) be the known nonempty support of an unknown leaf of any finite rooted tree whose leaves have the same depth. The reply to a leaf query is its common-prefix depth with the unknown. Repetitions are allowed, as are queries outside \(S\). The model includes finite prime-adic valuation charts and arbitrary product alphabets.

Fault allowances are \(a\) arbitrary replacements, \(b_+\) strict overstatements, \(b_-\) strict understatements, and \(u\) marked erasures. Each erroneous position is charged exactly once to an allowed type. Put \(c=b_++b_-\), \(D=2a+u+1\).

At any node \(v\), retain the children whose subtrees contain exactly one leaf of \(S\). Call their subtrees ports. Only nodes with at least two ports contribute. Write \(t_v\) for their number, \(w_i\) for the cheapest query price anywhere within port \(i\), \(W=\sum_i w_i\), and \(M=\max_i w_i\). The exact minimum price of a nonadaptive bank is the sum over contributing nodes of the *cheaper* of the following designs:
* **Skip the most expensive port:** price \((c+D)(W-M)\). Give each other port \(c+D\) queries.
* **Balance the effective multiplicities**, when \(D\ge2\): for \(D=2h\), price \((c+h)W\), using \(c+h\) queries in every port. For \(D=2h+1\), price \((c+h+1)W-M\), using \(c+h\) in the most expensive port and \(c+h+1\) elsewhere.

Each query in a port can be made at its cheapest leaf, even if that leaf has zero prior support. The empty sum is zero for singleton support. In unit prices and arbitrary replacement/erasure only, node \(v\) costs \(t_vD/2\) for even \(D\), and \(t_v(D+1)/2-1\) for odd \(D\). For example, support \(0,1,3\bmod4\) has just one contributing node, the odd pair. One appropriate probe repeated three times corrects one arbitrary fault, versus six probes on full support modulo four.

## 1. Exact pair separation

For two supported leaves \(x,y\) meeting at \(v\), every query in \(x\)'s child of \(v\) reports a strictly larger value for \(x\) than for \(y\). Queries in \(y\)'s child have the opposite sign; all others agree. Let the numbers in these two directions be \(m_x,m_y\). Their joint corruption balls are disjoint precisely when
\[
(m_x-c)_+ + (m_y-c)_+ \ge D.
\]
Indeed in each direction at most \(c\) discrepancies can be reconciled using only the two monotone budgets, one of them in each of the two candidate explanations. These resources for the opposite directions use disjoint allowances (overstatement for one candidate and understatement for the other, then the reverse). After spending them, at most \(2a+u\) further positions can be reconciled with replacements split between the two explanations or with common erasures. Conversely allocate in exactly that order to construct a shared observation whenever the inequality fails, taking an original endpoint value at each nonerased discrepancy. Necessity of the capacity bound does not assume an endpoint observation: at each nonerased differing position at least one eligible explanation either spent a replacement or moved toward the other endpoint with the designated monotone allowance.

## 2. Why internal branches are already paid for

A subtree containing two supported leaves has at least \(c+D\) queries in any valid internal bank: apply the pair inequality to those leaves; at least one direction contributes positively, and the two effective contributions sum to at least \(D\). Thus at any node, separation between two children is automatic if one of them contains at least two supported leaves and already has its internal bank. Only pairs of singleton-support children impose additional constraints. Their port subtrees are disjoint across all contributing nodes: any contributing descendant would force at least two supported leaves in the ancestor's port.

Consequently every feasible global bank pays for each distinct port constraint, and constructing the local banks independently meets every pair constraint by induction from the bottom. Empty, unary, and one-port nodes add no requirements. This reduction also proves that probes not in any contributing port can be discarded. Fixed-bank cost is not a function of the size of \(S\) alone: three leaves in three different root children need a three-way equality bank, whereas one root singleton and a deeper pair need only the pair's bank.

## 3. Solve a single port group

Let \(m_i\) be the multiplicity in port \(i\) and \(x_i=(m_i-c)_+\). The pair condition is \(x_i+x_j\ge D\). A zero effective multiplicity should be implemented by no queries; positive \(x_i\) costs \(w_i(c+x_i)\). If a zero exists it is unique, and all others need at least \(D\); skip a most expensive port.

If all effective multiplicities are positive, their cheapest assignment pairs the smallest multiplicity with a most expensive port. Either every effective multiplicity is at least \(\lceil D/2\rceil\), or the smallest is \(z<\lceil D/2\rceil\) and each other can be taken equal to \(D-z\). The cost in the latter regime is
\[
cW + zM + (D-z)(W-M).
\]
If \(M\ge W-M\), increasing \(z\) cannot help, and the skip design is at least as cheap: the excess over skipping is \((c+z)M-z(W-M)\ge0\). Otherwise the price is minimized at the balanced endpoint \(z=\lfloor D/2\rfloor\); for even \(D\) this agrees with the equal balanced choice. The possibility \(D=1\) leaves only the skip design as a required candidate: a positive query at every port is dominated. These are exactly the stated prices.

## Checks and connection to adaptive search

A brute-force integer replay checked 1,842 support/budget pairs on binary depth 3, ternary depth 2 and quaternary depth 1: all supports of size at most five, with pure replacement/erasure distances 1, 2, 3, enumerating all smaller fixed banks plus the formula-sized bank. The proof covers other distances, asymmetric faults, and weighted prices as well.

The adaptive bottom equality game has a complementary invariant that also handles unequal candidate allowances: if candidate \(i\) has \(r_i\ge0\) lies left and there are at least two candidates, the exact residual replacement-only cost is \(\sum_i(r_i+1)-1\). On a negative answer only the queried life counter falls; if this would eliminate the penultimate candidate, the adversary can answer positively instead and lower exactly the other counter. A query to a still-viable candidate always consumes at least one life unless it ends the game. Thus for full \(p\)-ary support the bottom level needs \(p(e+1)-1\) probes after the clean adversary spends \((p-1)(s-1)\) isolating it. This supplies another lower-bound proof for the full adaptive formula and explains why local ambiguity, rather than ambient depth, is the proper fixed-bank resource on sparse support.

This concerns the explicit valuation oracle, not descent of a global absolute shtuka.
