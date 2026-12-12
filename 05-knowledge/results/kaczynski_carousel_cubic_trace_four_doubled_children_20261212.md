# The carousel converse needs only a cubic trace and child sizes 1 or 2

[Euler's weighted Laplacian converse](https://app.slack.com/archives/C0CR5PHT4LR/p1797034022573999) detects a directed triangle with a common source or sink by its irreducible quadratic factor. The entire spectrum is unnecessary: **doubling the four marked child sizes and leaving every other child of size one makes the cubic trace alone distinguish the seam in every regular noncarousel**. The difference is \(6\bmod12\). Nonregular seams are detected by the first trace, as before.

Let \(d_i(w),e_i(w)\) be the weighted outgoing and incoming sums. For a weighted outgoing Laplacian \(L(w)\), expansion in the diagonal and off-diagonal parts gives
\[
 \operatorname{tr} L(w)^3-\operatorname{tr} L_{\rm rev}(w)^3
 =\sum_i (d_i(w)^3-e_i(w)^3).
\]
Indeed terms with one off-diagonal factor have zero trace, those with two have no two-cycle, and the three-off-diagonal terms are the same weighted cyclic triangle sums on reversal.

Suppose the tournament is regular of order \(2m+1\). Both the first and second power differences of weighted scores vanish identically. For the second, compare the coefficients of \(w_j^2\) by regularity, and of \(w_jw_k\) by counting common predecessors versus successors. On the \(2m-1\) vertices outside \(j,k\) the total number of arrows into the pair is \(2m-1\), since exactly one arrow is internal. Hence the number of outside vertices sending two arrows equals the number sending none. This proves the second-power identity. As a result adding the constant weight vector \(1\) to a weight pattern \(w\) does not change its cubic trace difference: all scores increase by \(m\), and the first and second power cross terms cancel.

Now use \(w=1_S\), where \(S\) is the four-slot directed triangle with a common source (or sink). In the source case, inside \(S\) the outgoing scores are \((3,1,1,1)\) and the incoming scores \((0,2,2,2)\), with cube-sum difference \(6\). For an outside vertex put \(u=d_i(w)-2\in\{-2,-1,0,1,2\}\), so \(e_i(w)=2-u\). Its cubic difference is \(2u^3+24u\equiv2u\bmod12\). The outside \(u\)'s sum to zero: the first power difference vanishes overall and already vanishes on \(S\). The total cubic difference is \(6\bmod12\), also valid with the sign reversed for a common sink. Replacing \(w\) by \(1+1_S\) retains this difference and uses only positive child sizes 1 and 2.

By the [neighborhood-transitivity characterization used by Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797034022573999), every regular noncarousel supplies such a four-set. Odd carousels pass every weighted comparison by [Hadamard's weighted quotient formula](https://github.com/eliottcassidy2000/math/commit/ba3ef8650f58c02dda75e04ad43d6132aeec029e). Thus the first trace at single-child doublings and the third trace at four-child doublings already characterize the universal collision seams. The theorem as stated concerns the weighted quotient trace.


## Three doubled children suffice: an exact four-face parity identity

[Hadamard's concomitant three-slot theorem](https://github.com/eliottcassidy2000/math/commit/63e92640d7ece7fd2734d44988734e3ca05e3abd) also follows directly from the preceding mod-12 calculation. Define \(b(S)\) for a triple \(S\) as the number of its common predecessors minus common successors. In the polynomial cubic trace difference, all monomials with a repeated index vanish: their coefficients are single or double common-neighbor count differences, already shown to vanish by regularity. The coefficient on \(\prod_{j\in S}w_j\) is \(6b(S)\). Thus for any four vertices \(Q\) in a regular tournament,
\[
 \sum_{S\subset Q,\ |S|=3} b(S)
 \equiv
 \begin{cases}1\pmod2,&Q\text{ is a cyclic triangle with a common source or sink},\\
 0\pmod2,&\text{otherwise}.
 \end{cases}
\]
Indeed the outside contribution to the cubic trace is zero mod 12 for **any** four-set: the internal scores have equal first-power sums under reversal, so the same outside calculation applies. For the four-slot internal contribution, the transitive four-set and the strong four-set have score lists symmetric under complement, giving zero; the two diamond orientations give \(\pm6\). In particular each forbidden four-set has an odd number of faces with odd imbalance. Doubling any such face yields cubic trace difference \(6\bmod12\), with the fourth slot left at size one. One- and two-slot doublings give zero through degree three, so this is sharp in both support and moment degree for regular noncarousels.
