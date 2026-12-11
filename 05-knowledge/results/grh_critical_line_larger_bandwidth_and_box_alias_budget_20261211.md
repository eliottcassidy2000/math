# Critical-line sampling buys two powers of the logarithm in the window range

**Conditional on the participating zeros lying on the critical line.** For the arbitrary positive primitive Dirichlet mixtures and arbitrary real centers of the [unbounded-center law](grh_unbounded_ordinate_centers_20261211.md), put \(\lambda=\log(1/L)\) and use its \(B=\sum_\chi w_\chi[\log(q_\chi/(2\pi L))+\log(1+|L\tau_\chi|)]\). The same normalized absolute two-term optimum, including the full bounded Mellin unweighting supremum for safe algebraic windows with algebraic \(e^L\), holds under
\[
                              L^2B/\lambda^2\to0 .
\]
The optimum is \(BJ_*+\sum_\chi w_\chi[H_{L\tau_\chi}(F_*)-J_*\log(1+|L\tau_\chi|)]+o(1)\). This is a consequence of the critical-line hypothesis, not a GRH proof. The previous [unconditional full-shift result](grh_full_shifted_budget_no_log_loss_20261211.md) still applies under \(L^2B=o(1)\).

There are two separate upgrades: a wider sampling bandwidth using the hypothesis, and an **unconditional** improvement of the algebraic box error using its actual alias profile.

## 1. Allow a controlled prime sum

Keep the bandlimited tests \(U_\pm=w*\rho_R\pm |w''|*B_R\) of the [prime-free sampling argument](grh_prime_free_spectral_sampling_second_order_20261211.md), but now choose their angular bandwidth \(H=C_0R\) to satisfy \(L H=\lambda/2\). The old error from imaginary displacement of zeros would grow on this strip; here there is no such displacement. With \(J=\frac12\int w\), the total variation estimate on \(w''\) gives
\[
 |\widehat U_\pm(\xi)|\ll J\min(1,|\xi|^{-2}).
\]
Indeed the first term uses \(\widehat w\), and the second term has Fourier modulus at most \(O(J/R^2)\) with support \(|\xi|\le C_0R\). The same argument works for the complex-shifted absolute profile by the local curvature estimate in the full-shift note.

In the [Dirichlet explicit formula](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12) for \(U_\pm(L(t-\tau_\chi))\), real translation adds only a unit prime phase. After normalizing the zero sum by a constant times \(L\), the frequency side at \(n\) uses \(\widehat U_\pm((\log n)/L)\). Thus the full prime-power contribution is bounded uniformly by
\[
 O\!\left(J L^2\sum_{2\le n\le \exp(LH)}
                  \frac{\Lambda(n)}{\sqrt n\,(\log n)^2}\right)
                   =O(JL^2e^{LH/2}).
\]
The last bound just uses \(\Lambda(n)\le\log n\), not a prime-count hypothesis. The real gamma remainder is \(O(LJ)\) as before. For the zeta pole terms, Fourier inversion with the same integrable Fourier bound gives strip sup \(O(Je^{LH/2})\), so their normalized cost is \(O(JLe^{LH/2})=O(JL^{3/4})\), even if the center moves.

With \(D(y)\) and \(h_s(y)\) as in the unbounded-center law, the mass error after replacing \(U_\pm\) by \(w\) is \(O(R^{-2}\int Dw)\) against the regularized moving density, plus \(O(J/R)\) for its bare logarithmic pole. Therefore, for the normalized samples,
\[
 {\cal S}_L(w)=BJ+\frac12\int w\sum_\chi w_\chi h_{s_\chi}
                 +O\big(L^{3/4}J+R^{-2}\int Dw\big).
\]
The real-axis sandwich makes this valid when the participating zeros are on the line; it is **not** an unconditional error estimate for the wider tests. Smooth positive physical regularization and Fatou give the corresponding coarse coercive lower bound for general signed profiles of bounded support, as before. Indeed the moving pole costs \(O(J)\) and \(D\gg\lambda\). With finite weighted integrals the same approximation gives the two-sided estimate. It follows by the same two-filter lower-bound argument (first cutoff at \(B^2\), then a variable tail cutoff) that the optimal unshifted law holds when \(R^{-2}B\to0\): the filtered mass becomes bounded, its log tails are tight, and the remaining trace error is \(o(1)\). For the shifted trial preprofile use the earlier physical factor \(e^{-uL/2}\) to dominate the centered \(O((uL)^2\log(2/(uL)))\) increase. The residual change is \(O(uL)\) uniformly in the centers, so the same full-shift upper bound holds for the raw preprofile. The zero shift supplies the lower bound.

## 2. The alias bank saves a factor \(P\) in the box error

Take the [near-linear grid](grh_safe_window_near_linear_mesh_20261211.md), \(P=\lceil B\log(2+B)\rceil\). Before reflection let \(A_P(y)\) be the raw trigonometric grid polynomial, of period \(Q=2\pi P\) in centered, symmetric grid coordinates. For \(|\epsilon|\le L\), its value and first derivative on one period satisfy
\[
         \int_{-Q/2}^{Q/2}
             (|A_P(y-i\epsilon)|+|A_P'(y-i\epsilon)|)\,dy\ll1.
\]
Indeed before rounding, it is the periodization of the shrunken continuum transform on that same line, by the exact alias formula and analytic continuation. The series converges uniformly on a fixed short strip: the inverse-linear weighted tail and the reproducing kernel give \(O((1+|y|)^{-2})\) there, also for the first derivative. Its period \(L^1\) bounds follow by unfolding. Before mass normalization the rounding changes these integrals by \(O(P^{-3})\), since the constant coefficient sum error before normalizing is \(O(P^{-4})\), also after one derivative; the mass normalizer itself is \(1+O(P^{-2})\).

The pointwise quadratic tilted-box comparison and inward reflection bound the excess over the physical raw ordinary-box comparison by a constant times
\[
             (L/P)^2\,(|y|+\epsilon)(1+|y|/P)^{-4}
                                     |A_P(y-i\epsilon)| ,
                  \qquad 0\le\epsilon\le L .
\]
This includes the mass ratios of the short exponential boxes, each \(1+O(L^2/P^2)\); the reflected grid is bounded above by the raw shifted grid in the inward direction. The differential factor was bounded by \(|y|+\epsilon\). Crucially, do not replace \(A_P\) by its supremum. Summing the other envelope over translated periods, including \(B+\log(2+|y|)\), gives \(O(P(B+\log(2P)))\) uniformly on the principal period. Its first derivative has the same bound (or better). Thus the function without \((L/P)^2\), and its distributional first derivative, have weighted \(L^1\) norms \(O(P(B+\log(2P)))\) by the displayed period estimate.

The [uniform Dirichlet zero count](https://arxiv.org/abs/2005.02989), used as a local bin bound, transfers these weighted integrals to the actual translated ordinate samples, **without** assuming the zeros lie on the line. On bins of width \(L\) in the scaled ordinate, \(L\sup v\le\int v+L\int |v'|\) for the nonnegative envelope, and the log count weight is comparable on each bin. After restoring the prefactor, the normalized error is
\[
                           O\!\left(\frac{L^2}{P}(B+\log(2P))\right)
\]
instead of \(O(L^2(B+\log(2P)))\). This completes the algebraic part of the conditional range because the box error is now negligible even at the larger \(B\); the continuum alias approximation and the physical-shift comparison are unchanged. The box estimate itself requires no critical-line hypothesis.

## Archive checks

[S65](../../00-navigation/S65.md) retains a native clock separately from its recorded macro: here the real sandwich and its complex extension need separate budgets. [S139](../../00-navigation/S139.md) uses companion-coordinate energy that a scalar bound discards; here unfolding the alias coordinates avoids charging the maximum grid modulus everywhere. [S248](../../00-navigation/S248.md) separates inherited and newly available symmetry, analogous to separating the old prime-free range from the conditional extra bandwidth. None of these analogies supplies an analytic premise.
