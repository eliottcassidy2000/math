# The stable reflection crossover remembers the one-jump constant

For the symmetric stable symbol \(e^{-|y|^\alpha}\), \(0<\alpha<2\), write \(A\) for the killed stable generator on \([0,1]\), \(Jg(x)=g(1-x)\), and \(H(u)=\operatorname{Tr}(J e^{-uA})\). Euler's relative reflection crossover is
\[
 R_\alpha(\lambda)=\exp\int_0^\infty (1-e^{-\lambda u})H(u)\,\frac{du}{u}.
\]
Let \(c=\Gamma(1+\alpha)\sin(\pi\alpha/2)/\pi\), the stable density tail coefficient. Then the next term after the square root is
\[
 \boxed{\displaystyle R_\alpha(\lambda)
  = C_\alpha^\ast\sqrt{\lambda}\left(1+\frac{c}{\alpha\lambda}+o(\lambda^{-1})\right),\qquad \lambda\to+\infty.}
\]
Here \(C_\alpha^\ast=\exp\int_0^\infty [H(u)-\tfrac12e^{-u}]\,du/u\). In particular the relative correction is \(1/(\pi\lambda)\) for Cauchy steps. The same coefficient \(c/\alpha\) was obtained by the [discrete, fixed-subcritical one-jump calculation](stable_jump_subcritical_one_two_jump_seams_20261210.md), but the limit here is taken *after* the critical stable scaling. This matching does not interchange those two limits.

## Reflected path identity and rare escape

Let \(X\) be the real symmetric stable Lévy process started at zero, \(X_0=0\). The reflected heat trace has the continuous counterpart of the discrete pinned-start formula:
\[
 H(u)=\tfrac12\Pr\!\left(\sup_{0\le t\le u}|2X_t-X_u|\le1\right).
\]
For a subdivision this follows by integrating the independent increments against the reflected endpoint relation \(z+X_u=1-z\), giving Jacobian \(1/2\). Refining along dyadic subdivisions checks that the path stays in the interval at all times by right continuity, including both endpoints. For killed heat kernels the same expression follows either by the bridge representation of the killed semigroup or by monotone subdivision of the nonnegative intermediate-kernel densities; whether the boundary is included does not change the following leading estimate. More explicitly, a reflected path staying strictly within a smaller closed strip gives a lower bound for the killed event, and staying within the closed unit strip gives an upper bound. The small-loss computation below is unchanged if \(>\) is replaced by \(\ge\), so any boundary convention yields the same first term.

Stable scaling reduces the escape probability to \(\Pr(M>u^{-1/\alpha})\) with \(M=\sup_{0\le t\le1}|2X_t-X_1|\). The Lévy jump intensity is \(\nu(dx)=c|x|^{-1-\alpha}dx\): indeed \(2c\int_0^\infty(1-\cos yx)x^{-1-\alpha}dx=|y|^\alpha\), by the gamma integral (including the continuous limit at \(\alpha=1\)). Split the Lévy process at jump cutoff \(\epsilon T\) into the compound Poisson large jumps and the centered small-jump martingale. The probability of at least two large jumps is \(O_\epsilon(T^{-2\alpha})\). The small-jump martingale variance over unit time is \(2c(\epsilon T)^{2-\alpha}/(2-\alpha)\). Doob's squared maximal inequality bounds the chance that its \(|2X_t-X_1|\) contribution exceeds \(\delta T\) by \(O_\alpha(\delta^{-2}\epsilon^{2-\alpha}T^{-\alpha})\). With exactly one large jump of size \(x\), the large-jump component has absolute reflected reading exactly \(|x|\) on both sides of the jump. Squeeze by jump thresholds \((1\pm\delta)T\), first taking \(T\to\infty\), then \(\epsilon\downarrow0\), then \(\delta\downarrow0\). The resulting limit is
\[
 \lim_{T\to\infty}T^\alpha\Pr(M>T)=\frac{2c}{\alpha},
 \qquad H(u)=\tfrac12-\frac c\alpha u+o(u)\quad(u\downarrow0).
\]
Unlike a finite-order union bound, this continuous split controls arbitrarily many small jumps.

## Extract the coefficient

The large-time trace decays exponentially (compact killed heat semigroup and positive first eigenvalue; the absolute reflected trace is bounded by the ordinary heat trace). Since \(H(u)-\tfrac12e^{-u}=O(u)\) near zero,
\[
 \log R_\alpha(\lambda)
  =\tfrac12\log(1+\lambda)+\log C_\alpha^\ast
    -\int_0^\infty e^{-\lambda u}[H(u)-\tfrac12e^{-u}]\,\frac{du}{u}.
\]
The last integral is \((1/2-c/\alpha)/\lambda+o(\lambda^{-1})\) by the small-\(u\) expansion, rescaling and exponential domination. This cancels the \(1/(2\lambda)\) from the first term, leaving precisely the stated correction.
