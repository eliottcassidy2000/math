# The optimal adaptive three-view clock is nearly uniform, with a sharp quadratic threshold

December 10, 2026. Complements the [fixed irrationality spectrum](https://github.com/eliottcassidy2000/math/commit/d18f8d43221183d558705a1cbb9b7e5834affc04), the [many-view algebraic clock](dickman_time_arrow_algebraic_marked_clocks_20261210.md) and the [stability of badly approximable clocks](https://github.com/eliottcassidy2000/math/commit/5aeaab02ba57b242ab3c72a5c2af25cb9de6656a). If the marked times may depend on resolution d, commensurability can break more abruptly than any fixed algebraic example.

Use the same exact-height stationary Dickman forward/reverse experiment, with successive gaps \(d\) and \(h=d+\beta d^2\), \(\beta\ge0\) fixed. Write \(e_\beta(d)\) for its equal-prior Bayes error. Then
\[
 \log (1/e_\beta(d)) =
 \begin{cases}
 \Theta_{\theta,\beta}(d^{-1}\log(1/d)),&0\le \beta<2,\\
 \Theta_{\theta,\beta}(d^{-2}\log(1/d)),&\beta\ge2.
 \end{cases}
\]
The second line is optimal in order among all clocks whose gaps stay comparable to d and whose number of views is fixed. These are exact readings, not timing uncertainty or noisy height measurements.

## Obstruction: the positive count in both directions matters at equality

Write the three heights \(x_0,x_1,x_2\). On a common-support density packet let \(k_j,\ell_j\ge1\) be forward and backward jump counts for gap \(h_j\), and \(N_j=k_j+\ell_j\). The no-jump sheets are mutually singular across the two explanations, as in the previous exact-view arguments. For \(S_j=(1-e^{-h_j})(x_{j-1}+x_j)\),
\[
 e^{-h_j}N_j\le S_j\le N_j,\qquad
 e^{-h_j}\le x_j/x_{j-1}\le e^{h_j}.
\]
Hence, with \(q=N_1\), the comparability and gap ratio give \(x_0=q/(2d)(1+O_\beta(d))\) and \(|N_2-q|=O_\beta(dq)\). If \(q<c_\beta/d\) for a sufficiently small constant, the totals must agree exactly.

In the same-total case put \(\Delta_j=x_j-x_{j-1}\). The forward and backward sums differ by \((1+e^{-h_j})\Delta_j\). Using the lower bound \(e^{-h_j}k_j\) for the former and upper bound \(\ell_j\) for the latter yields
\[
 \Delta_j\ge (k_j-\ell_j)/2-O_\beta(dq)
           \ge 1-q/2-O_\beta(dq).
\]
Meanwhile the difference of the two total sums expands uniformly as
\[
 S_2-S_1=d\{\beta q+\Delta_1+\Delta_2\}+O_\beta(qd^2).
\]
Since \(S_2\le q\) and \(S_1\ge e^{-d}q\), it follows that
\[
  (\beta-2)q+2\ \le\ O_\beta(dq).
\]
For \(\beta\ge2\), this forces \(q\gg_\beta d^{-1}\), including the equality case; the constant 2 would disappear if a zero jump count in one direction were incorrectly admitted. Thus common-support heights are \(\gg_\beta d^{-2}\) and the stationary tail gives the upper bound for the Bayes error. For any \(\beta\ge0\), the first gap alone gives \(q\ge2\) and heights \(\gg d^{-1}\).

## Two matching constructions

**Bounded packet when \(\beta<2\).** Choose a fixed integer \(q\ge2\) with \(|(\beta-1)q+2|<q\); such a q exists precisely here. On both edges prescribe \(k_j=1,\ell_j=q-1\), and put \(\Delta=1-q/2\). Use heights of the form
\[
 x_j=q/(2d)+b+j\Delta+d u_j,\qquad j=0,1,2.
\]
The first-order coefficients of \(S_j-q\) are \(2b+\Delta-q/2\) and \(2b+3\Delta+\beta q-q/2\). Their difference is \(\beta q+2\Delta=(\beta-1)q+2\). Choose b so that both coefficients lie strictly in \((-q,0)\), which is possible by that strict inequality. At leading order the forward and reverse sums are 1 and \(q-1\) respectively. At first order, their allowed coefficients on either edge are the intervals \((-1,0)\) and \((-(q-1),0)\), whose sum is \((-q,0)\). Choose a strictly interior split of each \(S_j\)'s coefficient; varying \(u_j-u_{j-1}\) adjusts the forward coefficient by exactly that amount and the reverse by its negative. Choose the two differences successively. The construction remains admissible in a cube of radius \(c d\), with margin a positive fixed multiple of d. Poisson count probabilities and packet densities then cost only powers of d beyond the stationary density at size \(1/d\).

**Universal packet at size \(d^{-2}\).** For arbitrary comparable positive gaps \(h_j=c_j(d)d\), with the \(c_j(d)\) bounded above and below, take \(q=\lceil C/d\rceil\), anchor the common height at \(x_*=(q/2)\coth(d/2)\), and in each direction choose the jump count nearest \(q\coth(d/2)\tanh(h_j/2)\) (the count is q at the anchor gap d). Now the admissible sum width is \(\asymp d q\), whereas rounding costs at most a fixed constant. Choosing \(C\) large places every required sum in a fixed relative interior, even on a cube of a sufficiently small fixed radius. This construction works whenever the number of comparable gaps is fixed, regardless of arithmetic of their ratios. By the explicit common-density estimate in the [many-view argument](dickman_time_arrow_algebraic_marked_clocks_20261210.md), it costs at most \(\exp(-O(x_*\log x_*+q\log(1/d)))\) in probability, and \(x_*\asymp d^{-2}\).

In particular, choosing the second gap exactly \(d+2d^2\) attains the strongest possible order with just three exact views, even though the normalized gap ratio tends to 1. It is the finite integral jump budget, including one required jump in *each* direction, that detects the tiny clock displacement.
