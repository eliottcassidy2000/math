# Odd robust reach across unequal child blocks

Extends [Euler's equal-block odd-cut result](https://app.slack.com/archives/C0CR5PHT4LR/p1796990803202029) and uses [Shannon's span-three cubic bank](https://github.com/eliottcassidy2000/math/blob/fdb0a253e4a958190c17e83ced61441616ff10b3/05-knowledge/results/shannon_nested_clock_optimal_report_banks_minimum_rank_reach_20261211.md).

Let \(r\ge4\) contiguous child blocks of lengths \(b_i\ge D+1\) already be internally protected. A report may join any eligible physical pair of rank distance at most \(R\), one report per pair. For odd \(D=2k+1\ge3\) and **even** \(r\), the exact least reach attaining the unrestricted optimum \(Dr/2\) new reports is
\[
 R_* = 1+\max_{2\le j\le r-2}(b_j+b_{j+1}).
\]
This remains true when other pairs can jump more than three quotient positions: the obstruction comes from each actual two-block separator, not from assuming globally bounded quotient bandwidth.

**Odd-degree separator lemma.** In a \(D\)-edge-connected multigraph, two degree-\(D\) vertices \(x,y\) cannot separate two nonempty sets \(A,B\) when \(D\) is odd. The cuts of \(A\) and \(B\) each require at least \(D\) edges to \(x,y\). Together they exhaust the available \(2D\) incident edges, so there are exactly \(D\) on each cut and no edge \(xy\). If \(x\) has \(a\) edges to \(A\), then \(y\) has \(D-a\) there, and the cuts that put one of \(x,y\) on each side have sizes \(2a\) and \(2(D-a)\). One is strictly below \(D\). The argument works with any number of components: take \(A,B\) as a nontrivial partition of them.

At the optimal report count with even \(r\), every contracted block has degree exactly \(D\). If \(R<b_j+b_{j+1}+1\), absolutely no report can jump over those two entire blocks. Their removal separates the two nonempty sides, which is forbidden by the lemma. This gives the lower bound.

For sufficiency use Shannon's simple span-three cubic bank on the quotient ranks and overlay \(k-1\) copies of the spanning cycle whose quotient order is odds forward and evens backward. The cubic bank supplies three edges to every cut and each cycle supplies two. The degree and edge count are optimal. A quotient chord of span three is demanded only once and has a physical pair at reach \(R_*\). For span two, the intervening child length \(b_j\) has at least one other interior neighbor of length \(D+1\) or more. Consequently \(R_*\ge b_j+D+2\), giving at least \(D+1\) physical pairs by fixing one endpoint at its closest edge and varying the other. Span-one pairs have at least the same required capacity. Thus all parallel quotient reports can use distinct physical pairs.

**Odd number of children: where the exception can live.** For odd \(r\) the optimum \((Dr+1)/2\) has exactly one degree-\(D+1\) quotient rank \(e\); every too-long pair-sum must involve it. Indeed the same separator lemma still applies to any two ordinary degree-\(D\) ranks. Therefore the too-long separators, if any, must be one pair or two consecutive pairs, and the latter must share the excess rank. This gives a computable lower bound by omitting from the maximum just the pairs containing a chosen \(e\), then minimizing over \(e\). Independently every interior child must be jumped by at least \(k\) reports, since the two prefix cuts on its boundaries together cost at least \(2D\) and its degree is at most \(D+1\).

The exception is real for unequal lengths. Set \(D=3,r=7\), \(b_4=B\ge8\) and all other \(b_i=4\). The cubic-plus-one quotient bank is
\[
 12,13,14,\ 23,24,\ 35,\ 46,47,\ 56,57,67 .
\]
Its two end triangles each have three attachments to the other side (two to rank 4 and one to the other triangle). A split triangle contributes two edges, and if there are no other crossing edges its three ports force the whole triangle to lie on one side: the two attachments to rank 4 agree, and the third attaches to the opposite triangle, which is either split (already pays two) or whole. In the latter situation, if the whole opposite triangle disagrees with rank 4, its own two attachments to 4 already cross. Thus all nontrivial cuts have size at least three (unsplit triangle cuts follow by contracting the two end triangles). There is no span-three chord crossing the big child length, and the edge \(35\) crosses it with reach \(B+1\). All other required distances are at most 9. Hence \(B+1\) is attained and is necessary since the large child must be jumped, unlike the even-rank forced pair sum \(B+5\). For the full odd/unequal class the separator condition above is necessary; no general sufficiency is asserted.
