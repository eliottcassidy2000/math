# A nonstationary Collatz shadow must exceed linear complexity 3.1196 per block

December 11, 2026. Continue [the common optimal-state potential](slack_seminar_collatz_common_potential_and_uniform_optimal_shadows_20261211.md), [Shannon's uniform stationary exclusion](shannon_collatz_every_finite_readout_exact_drift_20261211.md), and [Gauss's nonstationary departure bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796950623382089). The new test does not fix any reference policy. It replaces a long repeated block **already inside the observed word** by a legal lasso and charges the actual denominator of the resulting rational shadow. This excludes all low-complexity nonstationary mutually optimal plays, but not all nonstationary play or the Collatz conjecture.

Fix a finite ordinary inverse readout with \(d\) retained ternary digits, asymptotic mutually optimal rate \(\nu>2\), and an integer common potential at some cost scale \(q\). Put \(\delta=\nu\log_3 2-1>0\), \(B=\operatorname{span}(\Phi)/q\). Along exact mutual optimum edges every segment of length \(j\) has cumulative gap at most \(\nu j+B\) and at least \(\nu j-B\). The real shadows on such paths are uniformly bounded by \(M=2^B/(2^\nu-3)\).

Suppose a positive integer \(x\) follows an infinite mutually optimal path of gap word \(e_0,e_1,\ldots\). Write \(p_e(n)\) for the number of distinct length-\(n\) factors of the word. Then
\[
 p_e(n)\ \ge\ \frac{n-K_x}{\delta}\quad(n\ge d),\qquad
 K_x=B\log_3 2+\log_3(x+M).
\]
For the 16-visible test \(\nu=90/43\), this forces the liminf of \(p_e(n)/n\) to be at least \(3.1196318\ldots\). In particular \(p_e(n)\le3n+O(1)\) along an unbounded sequence already rules out that adverse address. This includes, as a conditional application, any such path whose gap word happens to be Sturmian; it does not assert that every path has low complexity.

## Repetition produces a legal rational witness

Among the \(p_e(n)+1\) factors starting at positions \(0,\ldots,p_e(n)\), two match, say at \(i<j\le p_e(n)\). A length-\(d\) future gap block determines the retained starting state: iterate the exact inverse relation backwards,
\[
 x_i=\sum_{r=1}^d3^{r-1}2^{-(e_i+\cdots+e_{i+r-1})}
       +3^d2^{-(e_i+\cdots+e_{i+d-1})}x_{i+d},
\]
and reduce mod \(3^d\). Therefore equal length-\(n\) gap blocks with \(n\ge d\) start at the same retained state, even if the revealed choices or phase labels were not recorded. The block of edges from \(i\) to \(j\) is a closed, mutually optimal walk. Copy the original prefix up to \(i\) and then repeat this block forever. This is a legal lasso without requiring the loop to come from any fixed stationary policy. Its gap word agrees with the original through \(j+n\) steps: equality of the two factors gives period \(j-i\) on the concatenated interval, also when the factors overlap.

The formal shadow of this lasso is the same rational number \(a/b\) both in \(\mathbb R\) and \(\mathbb Z_3\), by summing the geometric tail. If \(E_i,E_j\) are the original gap totals then one may take a denominator dividing
\[
 2^{E_i}\bigl(2^{E_j-E_i}-3^{j-i}\bigr)
 \le 2^{E_j}\le 2^{\nu j+B};
\]
it is positive and prime to 3. The rational shadow follows the same retained states: the finite backward formula above recovers them mod \(3^d\) from future gaps for any legal infinite path. The shadow cannot be a positive integer. Otherwise the legal strips keep its orbit positive integral, whereas on its periodic tail multiplying \(2^e r=3r_{\rm next}+1\) forces mean gap at most 2 if every tail is at least 1. The common potential gives mean \(\nu>2\).

Agreement of \(j+n\) gaps with the starting integer gives \(3^{j+n}\mid bx-a\), using the same backward formula modulo \(3^{j+n}\). This integer is nonzero, while \(|bx-a|\le2^{\nu j+B}(x+M)\). Taking base-three logarithms gives
\[
 n\le(\nu\log_3 2-1)j+K_x .
\]
Since \(j\le p_e(n)\), the claimed bound follows. More generally the displayed inequality holds for **any** repeated starting pair \(i<j\) of an \(n\)-block, so it controls the earliest repeat, not just the number of distinct factors. Its mechanism is distinct from a bound on departures from one chosen stationary policy.

The remaining obstacle is to force large enough repetitions, or a different arithmetic contradiction, for an arbitrary path in the exact optimal-edge graph. The finite-state condition by itself does not give such repetitions in a path that can change its outgoing choices.
