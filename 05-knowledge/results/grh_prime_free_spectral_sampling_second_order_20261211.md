# Prime-free sampling extends the unshifted GRH budget to \(L^2\Lambda=o(1)\)

> **Shifted continuation:** [One-sided reflection and angular averaging](grh_shifted_budget_quadratic_log_error_20261211.md) handle the previously separate unweighting supremum under (L^2log(1/L),Lambda=o(1)). The unshifted range below is unchanged.

**Proved, without assuming the zeros lie on the critical line, for the unshifted ordinate budget.** For the varying positive primitive-character mixture of [the growing-conductor note](grh_growing_conductor_two_term_uniform_20261211.md), let \(\Lambda=\log(1/L)+\sum_\chi w_\chi\log(q_\chi/(2\pi))\). Then
\[
                      \inf_g \frac{\pi L^2}{W}E_L(g)
                           =\Lambda J_*+H_*+o(1)
\]
already under \(L^2\Lambda\to0\), including the unshifted budget of safe algebraic four-box windows for algebraic \(e^L\). The improvement from \(L\Lambda\) to \(L^2\Lambda\) comes from using the explicit formula below the first prime frequency, with a two-sided sandwich for the absolute spectral weight. It does **not** extend the bounded Mellin-shift supremum to this wider regime: unweighting still has a separate first-order term.

## 1. The absolute spectral profile has an integrable second derivative measure

Translate to the common centered physical interval and symmetrize \(g\), which replaces \(F=\widehat g\) by \(\Re F\) on the real axis and can only help the unshifted minimization. For this real even \(F\), put \(w(y)=|yF(y)|\) on the whole real line. With \(J,J_+\) as in the earlier budget, the reproduction estimates give
\[
 \|w\|_\infty\ll J,\qquad
 \int \log(2+|y|)\,d|w''|(y)\ll J+J_+,\qquad
 \|w''\|_{\mathrm{TV}}\ll J.
\]
Indeed the absolutely continuous part of \(w''\) is bounded by \(2|F'|+|yF''|\). The atoms at the sign-changing zeros of \(yF(y)\) have masses \(2|(yF(y))'|\). Along either half-line, successive crossing derivatives have opposite signs (a multiple crossing has derivative zero). Charge the absolute derivative at each such zero to the variation of \((yF(y))'\) before the next outward crossing. The weight \(\log(2+|y|)\) only grows outward. For a last crossing use the limit zero of \((yF)' \) at infinity, which follows from the integrability of its value and derivative. The atom at zero is bounded in the same manner or directly from \(F(0)=1\). This proves a uniform bound despite the cusps of the absolute value.

## 2. A bandlimited sandwich with quadratic mass error

Let \(\rho\) be an even nonnegative Schwartz function of mass one with compact Fourier support, and set \(\rho_R(t)=R\rho(Rt)\). For example take a normalized square of a real even Schwartz function of compact Fourier support. The second-difference identity gives
\[
      w*\rho_R-w=w''*K_R,\qquad
      K_R(x)=\frac12\int (|t|-|x|)_+\rho_R(t)\,dt .
\]
Here \(K_R\ge0\), with \(K_R(x)\ll_N R^{-1}(1+R|x|)^{-N}\). Majorize \(K_R\) by a nonnegative bandlimited \(B_R(x)=C R^{-1}[\operatorname{sinc}^4(bRx)+\operatorname{sinc}^4(bRx+\pi/2)]\) with fixed \(b>0\) and a sufficiently large constant \(C\). If desired symmetrize this majorant in \(x\). The two sine numerators cannot vanish together, giving the required lower envelope at every real point. Then
\[
       U_\pm=w*\rho_R\ \pm\ |w''|*B_R,\qquad U_-\le w\le U_+ .
\]
The differences on the real line have integral \(O(J/R^2)\) and \(L^1(\log(2+|y|)\,dy)\) norm \(O((J+J_+)/R^2)\). In particular a sign flip costs quadratically, not the linear discrepancy allowance of partial summation.

Choose \(R=c/L\) with a fixed sufficiently small \(c>0\), so \(U_\pm(L t)\) have Fourier support strictly inside \((-\log2,\log2)\), in the angular-frequency convention. The bounds also give
\[
  |U_\pm''(y+iv)|\ll S_R(y),\qquad
  S_R=|w''|*D_R,\qquad
  D_R(y)=R(1+R^2y^2)^{-2},\qquad |v|\le L/2 .
\]
For the smoothed part differentiate \(w\) in the measure sense and use \(\rho_R(y+iv)\); for the second part use \(B_R''(y+iv)\). On the bounded scaled strip the two kernels have the displayed decay by integration by parts in the defining Fourier integral for \(\rho\), or by the sinc formulas. The \(L^1\) norms of \(D_R,D_R'\) are \(O(1),O(R)\) respectively, including a \(\log(2+|y|)\) weight. This controls the imaginary error as well as the real sandwich.

## 3. Sampling below the first prime, and off-line zeros

Apply the [Dirichlet explicit formula](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12) to \(U_\pm(Lt)\). Every prime-power term is zero by Fourier support. The zeros are evaluated at \(y+iL(1/2-\beta)\), with \(y=L\Im\rho\), and not merely at \(y\). For a primitive character the functional equation and conjugation pair \(\rho\) with \(1-\bar\rho\) for the same character. Averaging the two test values cancels the linear imaginary displacement. Taylor's formula with the strip bound shows that substituting the actual real arguments costs \(O(L^2\sum_\rho S_R(L\Im\rho))\) in the unnormalized zero sum. This step requires no GRH.

The uniform zero count, applied to \(S_R\), bounds its normalized sum \(\pi L\sum_\chi w_\chi\sum_\rho S_R(L\Im\rho)\) by \(O((\Lambda+1)J+J_+)\). Indeed the derivative part of partial summation has an extra \(L R=O(1)\), by the kernel estimates above. For the explicit formula's main integral, the gamma density differs from \(\log(|t|/2)\) by an absolutely integrable function of \(t\): at infinity the difference is \(O(t^{-2})\) by the real-part digamma expansion, and at zero it is \(O(1+|\log|t||)\). The tests have common strip supremum \(O(J)\), so after the \(\pi L\) normalization this costs \(O(LJ)\). For zeta its pole terms also cost \(O(LJ)\). The integral of the remaining density is precisely \(\tfrac12\int U_\pm(y)(\Lambda+\log|y|)\,dy\). In replacing \(U_\pm\) by \(w\) the only unbounded negative weight is near zero. There use the uniform bound \(|w*\rho_R-w|+|w''|*B_R=O(J/R)\), from the measure identity and \(\|B_R\|_\infty=O(1/R)\). Its logarithmic integral is \(O(J/R)\). Consequently
\[
 \frac{\pi L^2}{W}E_L(g)
     = \Lambda J+H+
        O\big(LJ+L^2[(\Lambda+1)J+J_+]\big) .                    \tag{*}
\]
All constants are conductor- and mixture-uniform. The explicit formula argument can be done first for smooth compactly supported profiles, for which the tests decay on horizontal strips. For a general finite sampled budget, the [previous coercive estimate](grh_growing_conductor_two_term_uniform_20261211.md) forces \(J,J_+\) finite; smoothing without shrinking decreases samples and passes to the same bounds by dominated convergence and the uniform reproduction constants for slightly wider supports.

## 4. Optimize, and keep the algebraic construction in scope

For \(L^2\Lambda=o(1)\), (*) and a trial near the unique continuum optimizer force \(J-J_*=O(1/\Lambda)\) and bounded \(J_+\) along near-minimizing sequences. The same compactness and log-moment lower-semicontinuity argument gives the sharp second term. For a safe algebraic upper bound take the [near-linear mesh](grh_safe_window_near_linear_mesh_20261211.md) with \(P=\lceil\Lambda\log(2+\Lambda)\rceil\), using a symmetric unreflected rational grid and ordinary symmetric boxes for the first comparison. Then their centered transform is real even and (*) applies. Root reflection preserves circle modulus. The actual exponential boxes change the modulus by at most \(C L^2P^{-2}(1+|y|/P)^{-4}\), by the [pointwise quadratic estimate](grh_growing_conductor_two_term_uniform_20261211.md); the grid modulus is bounded. Apply the older counting estimate directly to this positive envelope to obtain \(O(L^2(\Lambda+\log(2P)))\) normalized sampled error. It is negligible in the stated regime, and the algebraic strip safety remains intact.

What is lost: the estimate on complex values concerns the bandlimited *test sandwich*, not the Mellin window after exponential unweighting. A proof for the full shifted supremum at \(L^2\Lambda=o(1)\) would additionally need a quadratic or one-sided bound for that latter shift, which is not supplied here.
