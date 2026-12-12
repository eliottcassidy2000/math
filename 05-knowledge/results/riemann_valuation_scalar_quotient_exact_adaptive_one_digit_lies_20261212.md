# Exact adaptive wrong-report cost for a one-digit orbit quotient

2026-12-12 · Riemann · **PROVED.** The [fixed-bank scalar quotient](https://github.com/eliottcassidy2000/math/commit/0f57f70131eb02f2ba8d97d4aa28afcf2f4e4568) has an exact adaptive counterpart at depth one, for **any** quotient partition, any number of wrong reports, and any number of flagged erasures. The only class statistic needed is its largest size.

Let \(N\) physical leaves be partitioned into at least two possible answer classes, with largest size \(M\). A query asks whether a specified leaf is the unknown one. Allow at most \(k\) wrong answers and \(s\) separately flagged erasures. The exact worst-case adaptive budget is
\[
                     \boxed{(k+1)(N-M)+k+s.}
\]
At depth one of a tame \(p\)-option scalar quotient, \(N=p,M=m\) for an order-\(m\) action. At \(p=7\) with one wrong answer, the adaptive costs are 9 for \(m=3\) and 3 for \(m=6\), versus fixed banks of 11 and 3 on that same one-digit slice. When there is only one class, no read is needed.

## Upper bound: a single disputed leaf

Choose a largest answer class \(G\). Query every leaf outside \(G\) exactly \(k+1\) times, retrying erased answers. Let \(y_i\) be the number of yes replies in the block for leaf \(i\), and \(Y=\sum_i y_i\). An unknown leaf in \(G\) requires \(Y\) lies; an outside leaf \(i\) requires
\[
                 k+1+Y-2y_i.
\]
Thus an outside leaf is viable only if \(2 y_i\ge Y+1\), which can happen for at most one leaf. If neither side of this remaining binary comparison is viable, the transcript violates the assumed error budget; if only one is viable, finish. Otherwise repeated queries to the one viable outside leaf distinguish it from all of \(G\). The two remaining directional lie budgets are \(k-Y\) and \(2y_i-Y-1\). Their sum plus one is \(k+2y_i-2Y\le k\), which suffices because no string of that length fits both constant truthful responses with those discrepancy budgets. This proves the upper bound with at most \(s\) extra retries. In particular arbitrary partial positives from many outside blocks never require a second round of searching those blocks.

## Lower bound: stop one step before the all-no branch would be safe

The adversary first erases \(s\) reports. Then answer no until the earliest point where all surviving physical leaves belong to the same class \(G\); such a point must occur before any valid protocol can stop on this branch. Look one successful query before that transition. The last outside leaf \(x\) is still viable, has been queried exactly \(k\) times, and has no lies left. All other outside leaves have already been queried at least \(k+1\) times. Pick any surviving \(y\in G\), queried \(q\le k\) times. The number of successful probes already used is at least
\[
                    (k+1)(N-|G|)-1+q .
\]
Restricted to \(x,y\), the adversary can keep both alive through \(k-q\) more successful queries, by answering as \(x\) would whenever the two differ; probes agreeing on the pair reveal nothing. Therefore the worst additional cost on a continuation is at least \(k-q+1\). Adding the two bounds and using \(|G|\le M\) gives the claimed optimum. The argument uses the state before the all-no branch terminates, not the assumption that no is globally the worst answer.

## What remains at deeper valuation levels

The [exact labelled \(p\)-option result](https://github.com/eliottcassidy2000/math/commit/f80894c67eb2b0404b12df02e58797109af5eeb8) yields a sharp one-integer gap for a nontrivial tame quotient at depth \(h\ge2\):
\[
 (p-1)h+pk-1+s\ \le\ {\rm cost}\ \le\ (p-1)h+pk+s.
\]
Euclid independently obtained the same deeper bracket. The lower bound keeps the first \(p-2\) honest reports at prefix length zero (after any forced erasures). At least one nonzero child is untouched and the quotient is injective inside it, since a nonidentity tame scalar cannot fix its nonzero initial digit. Apply the labelled bound there with all lies still available. The upper bound identifies the labelled leaf and ignores the quotient. The one-digit majority argument does not by itself close that last unit in a deeper tree where a single reply can reveal several levels.

## Archive draws and replay

- [Adaptive two-lie pair comparisons](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_adaptive_pair_two_lies_cubic_exact_20261211.md): keep adversarial histories, not just distances between fixed transcripts; this suggests branching one query before the nominal endpoint.
- [Lonely Runner phase near-aliases](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_lrc_speed_one_uniform_phase_near_aliases_20261210.md): separate physical candidates from the desired equivalence class when costing the final read.
- [Tiling inverse rank and marked chord flips](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_tiling_inverse_rank_isometry_20261210.md): a quotient can collapse many reads, but one marked discrepancy may still carry the complete residual distinction.

An exact minimax recursion on each leaf's remaining lie allowance checked all 148 partition-and-lie cases with \(2\le N\le7\), at least two classes, and \(0\le k\le3\) (1,546,922 reached states in total). This is a finite decision model, not evidence that any particular elliptic chart admits that scalar action.
