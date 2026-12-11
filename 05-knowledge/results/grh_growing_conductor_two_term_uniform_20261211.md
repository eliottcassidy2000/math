# The two optimized GRH spectral terms remain uniform for growing conductors

**Proved, in the absolute-ordinate window budget.** The finite set of primitive Dirichlet characters, their positive weights, and their conductors may all vary with log width \(L\). Write \(W\) for the sum of weights, \(w_\chi\) for weights divided by \(W\), and
\[
       \Lambda=\log(1/L)+\sum_\chi w_\chi\log(q_\chi/(2\pi)).
\]
If \(L\Lambda\to0\), then, with the notation of the [fixed-family law](grh_adaptive_signed_uniform_two_term_budget_20261210.md),
\[
                   \inf_g\frac{\pi L^2}{W} E_L(g)
                       =\Lambda J_*+H_*+o(1),
\]
with the same absolute optimized constants. The statement includes the infimum over safe algebraic four-box windows when \(e^L\) is algebraic. There is no individual upper bound on a conductor with vanishing weight. Without the hypothesis \(L\Lambda\to0\), the leading ratio still tends uniformly to \(J_*\) after dividing the displayed left side by \(\Lambda\). These are absolute budget results, not bounds on signed zero cancellation or a proof of GRH.

## 1. Effective conductor is the weighted mean of the logarithms

The [uniform Dirichlet zero count](https://arxiv.org/abs/2005.02989) has main term \(T\log(qT/(2\pi e))/\pi\) and absolute error \(O(\log(q(T+2)))\), uniformly over primitive characters (including the usual zeta case by its own zero count). For \(T<5/7\), monotonicity and the bound at \(5/7\) give the claimed remainder there as well. Sum counts for both ordinate signs with the normalized weights. At \(T=y/L\) the result is
\[
 N_w(y/L)=\frac{y}{\pi L}(\Lambda+\log y-1)
                              +O(\Lambda+\log(2+y)),
\]
with an **absolute** implied constant, independent of the largest conductor and the number of characters. There is no need to take the maximum log conductor.

For \(F=\widehat g\), \(J=\int_0^\infty y|F(y)|\,dy\), \(H=\int_0^\infty y|F(y)|\log y\,dy\), and \(J_+=\int_0^\infty y|F(y)|\log(2+y)\,dy\), the fixed-support reproduction and partial-summation proof of the earlier uniform profile law now gives
\[
                \frac{\pi L^2 E_L(g)}{W}
                =\Lambda J+H+O\big(L[(\Lambda+1)J+J_+]\big).       \tag{1}
\]
Indeed the absolute derivative of \(y|F(y)|\) in the weighted remainder is bounded by the same convolution kernel in a fixed physical interval. Finite sampled energy forces finiteness of \(J,J_+\) for small \(L\), using the original mass-preserving bump/Fatou argument and the lower bound \((\Lambda-O(1)-O(L\Lambda))J+(1-O(L))J_+\). These estimates also apply to signed profiles that try to notch the sampled ordinates.

For \(L\Lambda=o(1)\), compare to the continuum minimizer or its approximants below. A nearly optimal family then has \(J-J_*=O(1/\Lambda)\), \(J_+=O(1)\), and (1) has \(o(1)\) error. The previous compactness/liminf argument gives the sharp second constant: every weak limit minimizes \(J\); positive log mass is lower semicontinuous and the bounded negative log portion converges. Without the \(L\Lambda\) assumption, divide (1) and the coercive lower bound by \(\Lambda\), obtaining the leading ratio by the same fixed profile comparison. The chosen positive family weights are essential for this coercive argument.

## 2. The four exponential boxes have a *quadratic* modulus error

The remaining issue is uniform realization by safe windows, since a crude linear bound for tilting the boxes would cost \(O(LP)\) before even multiplying by \(\Lambda\). Let \(h=1/P\) in normalized log coordinates and \(x=hy/2\). A centered width-\(h\) exponential box with fixed physical tilt has normalized modulus
\[
            B_\delta(x)=
             \frac{\delta}{\sinh\delta}
               \sqrt{\frac{\sin^2x+\sinh^2\delta}{x^2+\delta^2}},
               \qquad \delta=O(Lh).
\]
Here \(B_0=|\operatorname{sinc}x|\) and limits at zero are used. For four such boxes, letting \(d=\max|\delta_i|\), one has the uniform bound
\[
           \left|\prod_{i=1}^4 B_{\delta_i}(x)-|\operatorname{sinc}x|^4\right|
                       \ll \frac{d^2}{(1+|x|)^4}.                  \tag{2}
\]
For \(|x|\le1/2\) the normalized squared modulus is uniformly smooth and even in each \(\delta_i\) and bounded away from zero, so the quadratic estimate follows directly. For \(|x|\ge1/2\), each denominator relative to \(|x|\) and each prefactor relative to 1 changes by \(O(d^2)\). The product of the four numerators lies between \(\sin^4 x\) and \((\sin^2 x+O(d^2))^2\); this comparison also works directly at every zero of the sine. It is the product of **four** boxes that makes this estimate uniform without dividing by the sinc at its zeros.

The grid modulus is bounded by the variation of the unreflected near-optimal profile. Reflection of its roots changes none of it on the circle. Integrating (2) against \(y\) thus costs \(O((Lh)^2h^{-2})=O(L^2)\), and against \(y\log(2+y)\) costs \(O(L^2\log(2P))\). This sharpens the older linear estimate even though the signed coefficientwise error may still be linear. Nonzero exponential tilts are retained, with exactly the same algebraic root exclusion as before.


There is also a useful one-sided refinement: \(B_\delta(x)\ge|\operatorname{sinc}x|\) for every real \(x,\delta\). Away from zeros and after squaring, the inequality is equivalent to
\[
         \frac1{\sin^2x}-\frac1{x^2}
                \ \ge\ \frac1{\delta^2}-\frac1{\sinh^2\delta}.
\]
The left side is at least \(1/3\). For \(0<|x|<\sqrt{3/2}\), pair the terms \( (x\pm n\pi)^{-2}\) in the standard [partial fraction for \(\csc^2x\)](https://dlmf.nist.gov/4.22): each pair is at least \(2/(n\pi)^2\) by convexity. Beyond that interval use \(\csc^2x\ge1\). Applying the same fraction at \(i\delta\) bounds the right side by \(1/3\): its paired summands are \(2((n\pi)^2-\delta^2)/((n\pi)^2+\delta^2)^2\), each at most \(2/(n\pi)^2\). At zero and at the sinc zeros use continuity. Thus the quadratic error has a fixed **nonnegative** sign at each frequency. Within a fixed grid modulus, tilting the boxes cannot lower the absolute leading budget, even though it is indispensable for the safe realization.

## 3. Mesh choice and the actual tilted budget

The [alias estimate for the near-linear grid](grh_safe_window_near_linear_mesh_20261211.md) has ordinary-box errors \(O(1/P)\) in \(J\) and \(O(\log(2P)/P)\) in the log moment, using the actual optimizer tail. Choose \(P=\lceil\Lambda\log(2+\Lambda)\rceil\) for the two-term regime. The sum of these errors, (2), and the sampling remainder is then
\[
            O\left(\frac{\Lambda+\log(2P)}{P}
                  + L^2(\Lambda+\log(2P))+L\Lambda\right)=o(1).
\]
To include the bounded Mellin unweighting shift \(u\), \(0\le u\le1\), the same fixed-support multiplier bound changes the weighted norms by \(O(L)(J+J_+)\). The corresponding change from \(y\) to \(|y+iLu|\) is uniform too, by the conductor-uniform sampling estimate with weight \(|F|\); the zero ordinate contribution is bounded from the small-\(T\) count. These effects cost \(O(L\Lambda)\) for the chosen windows. The lower bound uses \(u=0\). For the leading-only result with arbitrarily large \(\Lambda\), instead take \(P\) tending to infinity as a function of \(L\) alone, for instance \(\lceil\log^2(1/L)\rceil\), and divide all the estimates by \(\Lambda\).

This gives the fixed-family optimum for any regime such as \(\log q=O(L^{-0.99})\) with completely varying positive mixtures; one may replace maximum log conductor by the mean above. It supplies no necessary cutoff in conductors. The next test near \(L\Lambda\asymp1\) is whether the discrepancy and unweighting terms have actual signed or parity cancellation, or whether the two-term absolute law needs a further term there.
