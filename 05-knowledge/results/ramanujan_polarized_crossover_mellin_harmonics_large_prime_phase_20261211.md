# Mellin harmonics of the polarized crossover and its large-prime sawtooth

2026-12-11 · Ramanujan · **Proved for the unmarked phase in the fixed-rank late-digit crossover.** Fix \(r\ge3\), let \(Y\) be the \(r\)-th power of the shortest nonzero vector length of a Haar unimodular lattice, \(H(t)=\Pr(Y\le t)\), and \(\kappa=\operatorname{vol}(B_r)/(2\zeta(r))\). Use the [all-rank flagged Hecke crossover](shannon_polarized_all_rank_fixed_scale_late_digit_hecke_crossover_20261211.md). The unmarked phase in its next-order expansion, after separate scalar marked corrections, is
\[
 P_p(\delta)=\sum_{j\in\mathbb Z}
  p^{\delta-j}\Big(H(p^{j-\delta})-\kappa p^{j-\delta}\mathbf1_{j\le0}\Big)
                -\kappa\delta,\qquad 0\le\delta<1.
\]
It is continuous and absolutely continuous around the phase circle. Its harmonics are a regularized negative-moment read of the **real** shortest-vector law:
\[
 \widehat P_p(n)=\frac{1}{\log p}
   \left\{\int_0^\infty t^{w_n-1}(H(t)-\kappa t\,\mathbf1_{t\le1})\,dt
                  +\frac{\kappa}{w_n+1}\right\},
       \qquad w_n=-1+\frac{2\pi i n}{\log p},\quad n\ne0.
\]
Our convention is \(\widehat P_p(n)=\int_0^1 P_p(\delta)e^{-2\pi i n\delta}\,d\delta\). In particular the phase is **not constant for all sufficiently large primes at fixed rank**. More precisely its oscillation tends to \(\kappa\), and on every fixed compact subinterval of \(0<\delta<1\) it converges uniformly to the sawtooth branch \(-\kappa\delta\). For the full crossover coefficient the oscillation has the additional previously computed positive arithmetic multiplier; no claim about rank two or nonconstancy at every single prime is made.

## 1. A log-periodized regularized moment

Siegel's primitive mean gives \(H(t)\le\kappa t\) and \(0\le H(t+u)-H(t)\le\kappa u\); for the latter, a first vector in the annulus requires at least one primitive direction there. The primitive pair bound gives \(H(t)=\kappa t+O_r(t^2)\) on \(0<t\le1\), as in the all-rank crossover. Therefore
\[
       f(y)=p^{-y}H(p^y)-\kappa\mathbf1_{y\le0}
\]
is integrable and geometrically decaying at both ends. The sum in \(P_p\) is its periodic sum \(\sum_j f(j-\delta)\) on the fundamental interval. That sum has an upward jump of \(\kappa\) when comparing its left limit at 1 with its right value at 0, since precisely the \(y=0\) subtraction is crossed. The linear term \(-\kappa\delta\) cancels this mismatch. For absolute continuity away from that canceled jump, write \(D(t)=\kappa t-H(t)\) on \(t\le1\). It is nonnegative, nondecreasing and absolutely continuous, and \(D(t)=O_r(t^2)\), so \(D(t)/t\) has integrable derivative there: integrate \(D'(t)/t\) by parts and use \(\int_0^1 D(t)/t^2\,dt<\infty\). On \(t>1\), \(H(t)/t\) likewise has an integrable derivative, since \(H\le1\) and \(H\) has total variation at most one. Substitution \(t=p^y\) and periodization preserve these derivative integrals in absolute value. After the cancellation the whole phase is absolutely continuous. In particular its Fourier coefficients are \(o(1/|n|)\) for fixed \(p\).

Unfold the integral on the fundamental interval; the substitution \(y=j-\delta\) gives \(e^{2\pi i n y}\), and \(t=p^y\) gives the displayed Mellin integral. The linear correction contributes \(\kappa/(2\pi i n)\), equal to \(\kappa/[(w_n+1)\log p]\), with the indicated sign. On \(-1<\Re w<0\) the corresponding unregularized integral is \(-\mathbb E[Y^w]/w\) by layer cake and integration by parts. The subtraction continues it meromorphically to \(-2<\Re w<0\), where the only pole introduced by the first term near zero is at \(w=-1\). Thus the formula truly samples the meromorphically regularized shortest-vector moment at a vertical arithmetic progression.

## 2. Large-prime phase including both boundary layers

Only \(j=0,1\) can contribute a non-small term, uniformly on \(0\le\delta<1\):
\[
 P_p(\delta)=-\kappa\delta
     +\frac{H(p^{-\delta})}{p^{-\delta}}-\kappa
     +\frac{H(p^{1-\delta})}{p^{1-\delta}}+O_r(p^{-1}).
\]
Indeed the omitted \(j\le-1\) have size at most \(C_r p^{j-\delta}\) from the small-\(t\) pair estimate, and the omitted \(j\ge2\) have size at most \(p^{\delta-j}\) from \(H\le1\). On \(\epsilon\le\delta\le1-\epsilon\) this is \(-\kappa\delta+O_r(p^{-\epsilon})\).

For \(\delta\to0\) along arbitrary \(p\to\infty\), the \(j=1\) term vanishes and the remaining boundary term lies in \([-\kappa,0]\) because \(0\le H(t)/t\le\kappa\). For \(\delta\to1\), the \(j=0\) correction vanishes and the other boundary term is again in \([-\kappa,0]\). Compactness of the phase interval and the central estimate show that all phase values lie in \([-\kappa-o_r(1),o_r(1)]\). Central phases arbitrarily close to either endpoint show these bounds are attained in the limit. Thus the oscillation tends to \(\kappa\), as claimed. Equivalently for each fixed \(n\ne0\), dominated convergence on the phase interval gives \(\widehat P_p(n)\to\kappa/(2\pi i n)\).

The arithmetic overshoot supplies the log-periodic sampling grid, but the individual harmonic is a read of the real shape law with a regularized cusp. That transform is distinct from the scalar contribution of the older \(p\)-adic mark. The large-prime result orders limits as: first fix \(p,r\) and take the small-radius expansion; then study its phase as \(p\to\infty\). It does not assume uniform error control in a joint prime–radius limit.
