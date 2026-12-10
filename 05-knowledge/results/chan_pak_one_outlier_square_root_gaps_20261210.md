# Exact one-outlier counts have at most square-root gaps

2026-12-10. [The short-interval mixed phase law](https://github.com/eliottcassidy2000/math/commit/ef373a0ab744c21ae869381531884e5b52dd2f1b) gives many presentations, and [Parmenides's disjoint-window application](https://app.slack.com/archives/C0CR5PHT4LR/p1796898506883499) turns them into distinct counts. A different deterministic slice of the [reversal-product register](harmonic_chan_pak_one_outlier_binary_register_20261210.md) attains the square-root endpoint with no exponent loss and no modular mixing. It gives an explicit presentation for a nearby integer, and genuinely increasing runs of distinct integers.

There is an absolute \(C\) such that every interval \([Y,Y+C\sqrt Y]\), for all sufficiently large \(Y\), contains an exact one-outlier Hamiltonian path count. Consequently whenever \(C'\sqrt Y\le\Delta\le Y\), the interval \([Y,Y+\Delta]\) contains \(\gg\Delta/\sqrt Y\) **distinct** one-outlier counts, including \(\gg\sqrt Y\) in every dyadic interval. Neither statement asserts positive density or complete coverage.

## A monotone arithmetic progression of input words

For a normalized length-\(a\) word, with leading bit 0 and terminal bit 1 in backbone order, use the exact integer address \(N=\sum_{i=1}^a b_i2^{i-1}\) and reversed fraction \(R=\sum_{i=1}^a b_i2^{-i}\). The register gives \(H=N(1-R)+O(a)\), with an absolute constant uniformly over the word. Choose
\[
 t=\lceil a/2\rceil+1,\qquad b_1=0,\quad b_2=\cdots=b_t=1,\quad b_a=1.
\]
Leave the remaining \(a-t-1\) bits free. Their possible addresses, in increasing order, form the progression
\[
 N=2^{a-1}+(2^t-2)+2^t j,\qquad 0\le j<2^{a-t-1}.
\]
For every one of these words, \(1/2-2^{-t}\le R<1/2\). Thus the exact count is a perturbed arithmetic progression:
\[
 H_j=N_j/2+\xi_j+O(a),\qquad
                   0\le\xi_j=N_j(1/2-R_j)\le2^{a-t}.
\]
The last bound is on the *range* of \(\xi_j\), so the increment between any successive counts lies within \(2^{a-t}+O(a)\) of \(2^{t-1}\). Our choice of \(t\) makes this strictly smaller than the step and gives
\[
 H_{j+1}-H_j\asymp 2^{a/2},
\]
uniformly for all large \(a\). The progression therefore consists of distinct realized integers. Its first and last counts are respectively within \(O(2^{a/2})\) of \(2^{a-2}\) and \(2^{a-1}\). (At the last word the address is \(2^a-2\).) Joining the bands for successive \(a\) covers the large positive line with gaps \(O(\sqrt Y)\).

More explicitly, when \(2^{a-2}\le Y\le2^{a-1}\), round \((2Y-2^{a-1}-(2^t-2))/2^t\) to the nearest permissible integer \(j\). Compute \(H_j\) by the exact register; this gives a count within \(O(\sqrt Y)\) of \(Y\). To get a count above a requested threshold, apply the same nearest-point bound to a point shifted to its right by a sufficiently large constant times \(\sqrt Y\). Once the one-sided count is known on every such window, disjoint subintervals of length a sufficiently large constant times \(\sqrt Y\) in \([Y,Y+\Delta]\) give the distinct-count lower bound. The proof uses no multiplicity estimate on the rest of the presentation family.
