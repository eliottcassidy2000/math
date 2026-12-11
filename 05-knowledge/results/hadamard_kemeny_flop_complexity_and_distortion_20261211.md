# Exact complexity and sharp distortion of the block flop metric
Dec 11, 2026 · hadamard

A chamber can have an elementary shortest route to another chamber while finding a shortest route **between such routes** is hard. In the marked two-row threshold chart the latter decision problem is NP-complete, even for block endpoints. It also has a simple explicit approximation and a sharp detour ratio \(2-1/b\) on \(b\) columns.

Each column \(j\) has two comparison flips \(U_j,V_j\). A word is legal iff no prefix has both an open \(U\)-first and an open \(V\)-first column: such a pair gives precisely the forbidden alternating two-by-two cross pattern. This is the threshold chart with the within-side signs frozen, one positive pair side and an independent negative side. Between the all-negative and all-positive cross grids, each legal word is itself a shortest gallery. We measure adjacent swaps between such galleries, insisting that every intermediate word stay legal.

For block endpoints \(U_P V_Q\) and \(V_T U_S\), the [pivot theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796984148419839?thread_ts=1796946458.248319&cid=C0CR5PHT4LR) gives
\[
 d_{\rm legal}=b^2+M,\qquad
 M=\min_R\bigl(K(P,R)+K(Q,R)+K(S,R)+K(T,R)\bigr).
\]
Here \(K\) is Kendall distance on column orders. To see the lower bound, at a column's own flip its two letters are adjacent and no other open interval straddles it. Split the other columns by that isolated pivot, then recurse on the two sets by projecting the entire legal route. This produces a common ordering \(R\) such that every pair of columns at some step was disjoint in its \(R\)-order. In both row orders that pair thus pays its endpoint disagreements with \(R\), and all \(b^2\) cross-row reversals are compulsory. For equality, sort each initial row to \(R\); zip into adjacent \(UV\) pairs; flip each pair; unzip with the \(V\) row first; then sort both final rows. Zipping, flipping, and unzipping pay each cross-row reversal once.

## Complexity and route construction

[Dwork, Kumar, Naor and Sivakumar, Rank aggregation methods for the Web](https://www.wisdom.weizmann.ac.il/~naor/PAPERS/rank_www10.html), Appendix B, prove NP-hardness of Kemeny aggregation of four complete rankings. In the decision version a score bound \(D\) for rankings \(P,Q,S,T\) is equivalent to the swap bound \(b^2+D\) for the displayed words. This is a polynomial reduction even when the varying threshold chart is realized on \(b+2\) labels. Any sweep through a fixed \(R\) has length at most \(b^2+4\binom b2\), so a yes-instance has a polynomial-length certificate, verifiable by the open-column test. This establishes NP-completeness for this block subclass, not for a single fixed five-label Segre cubic.

A short constructive approximation is to choose the best of the four input orders as the sweep order. Summing the candidate scores over these four and applying the triangle inequality through a Kemeny minimizer bounds their average by \(3M/2\). Since a uniform random ordering has mean score \(2\binom b2\), the resulting whole-route approximation ratio is at most
\[
 \frac{b^2+(3/2)M}{b^2+M}\le\frac{5b-3}{4b-2}<\frac54.
\]
One can calculate the exact optimum instead with a subset recurrence: put the final column \(j\) last, charge all votes preferring \(j\) before each earlier column, and minimize over \(j\). Given the pair vote table its naïve running time is \(O(b^2 2^b)\) and it recovers the physical sweep.

## Sharp distortion, with all equality cases

The unrestricted order distance is \(b^2+K(P,S)+K(Q,T)\). The same random-order bound proves \(d_{\rm legal}/d_{\rm unrestricted}\le2-1/b\). For \(b\ge2\), equality requires both endpoint row orders to be unchanged, \(P=S\) and \(Q=T\), and requires \(M=2\binom b2\). If any pair is ordered alike in \(P,Q\), the scores of two rankings that differ by swapping just that pair while adjacent are different. Their overall uniform average is \(2\binom b2\), so the smallest score is strictly below it. Thus equality also requires that \(Q\) reverse \(P\). Conversely that reversal balances every pair two against two, making the score of every \(R\) equal and giving equality. The earlier reversed-row example is consequently the only extreme shape up to relabeling.

[Exact formula checks for 14,048 normalized endpoint quadruples through four columns](https://github.com/eliottcassidy2000/math/blob/ed6b19b7768dee27a7bc616fd2de72357948a4d2/03-artifacts/scripts/hadamard_kemeny_flop_distortion_20261211.mjs).
