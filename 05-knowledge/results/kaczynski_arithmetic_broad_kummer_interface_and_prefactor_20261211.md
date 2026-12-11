# Broad-interface Kummer failures on actual primes, including the microscopic prefactor

2026-12-11 · Kaczynski. Transfers [Euler's moving-to-zero exponent interface](https://app.slack.com/archives/C0CR5PHT4LR/p1797020312155969) and [entropy term](https://app.slack.com/archives/C0CR5PHT4LR/p1797020321300989) to the arithmetic prime sample, using the [complex-moment method for fixed exponent](kaczynski_actual_kummer_tail_prefactor_and_exponential_overshoot_20261211.md).

Let \(p\equiv5\bmod8\) range in \([X,2X]\), mark its actual odd base-2 failures, and use \(\alpha=\beta/\log z\) with fixed \(\beta>1/2\), \(z\to\infty\). Set \(m=2\beta\), \(u=S_\alpha(z)=\sum_{3\le q\le z}\log q/q^\alpha\). Let \(K\) be the independent model cumulant with \(\rho_q=1/[q(q-1)]\), and \(t\) its exact saddle \(K'(t)=u\). A sufficient quantitative range for this proof is
\[
             z^{P_\beta}=o(\log\log X),\qquad
             P_\beta=2+\frac{3e^\beta}{e\beta}.
\]
In this range the hard-conditioned arithmetic empirical marks
\[
 \left.\frac{\log z}{z}\sum_{q\mid (p-1)/\operatorname{ord}_p(2)}
            \delta_{q/z}\ \right|\ B_\alpha(p)\ge u
\]
converge vaguely in probability to \(f(x)\,dx\) on \((0,\infty)\), where
\[
 f(x)=\frac{\Theta}{\Theta+x^m},
 \qquad \Theta=\left(\frac{\sin(\pi/m)}{\pi/m}\right)^m .
\]
In fact with \(s_t=t\sqrt{K''(t)}\sim2\sqrt{z\log z/m}\),
\[
 \Pr_X(B_\alpha\ge u)\sim \frac{e^{K(t)-tu}}{\sqrt{2\pi}\,s_t},
 \qquad
 \left.t(B_\alpha-u)\right|\{B_\alpha\ge u\}
                           \Longrightarrow {\rm Exp}(1).
\]
In particular Euler's model entropy gain \(-\log\Theta\cdot z/\log z\) holds on actual primes too. This is a sufficient range, not a claim of optimal arithmetic range or a statement about the empty Artin fibre.

## Transfer complex moments without a deterministic tail truncation

Euler's model saddle gives \(t=2e^\beta+O(1/\log z)\), and \(K'(t)=u\). On \(|\omega|\le A\) the absolute coefficient of a prime \(q\) in the complex moment is at most \(C_A(e^{t w_q}-1)\). No deterministic weighted tail is needed, which is important when \(\alpha\downarrow0\). For all \(q\), \(w_q\le1/(e\alpha)\). With \(\xi=\alpha/4\) the logarithm of the absolute eligibility product is bounded by
\[
 \log\prod_q(1+C_A (e^{t w_q}-1)q^{-1+\xi})
 \ll_A e^{t/(e\alpha)}t\sum_{n\ge2}\frac{\log n}{n^{1+\alpha-\xi}}
 \ll_{\beta,A} z^{3e^\beta/(e\beta)}(\log z)^2 .
\]
This uses \(e^{t w}-1\le t w e^{t w}\), and the series bound follows by an integral. In particular the displayed log is \(o(\log\log X/\log z)\) in the chosen range.

Expand the arithmetic moment over all \(q\le2X\) (larger \(q\) cannot divide the index). For odd squarefree \(d\le D=(\log X)^{1/100}\), use the [quantitative small Kummer comparison](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807) with a relative error smaller than every inverse power of \(\log X\). The absolute coefficient sum times the model probabilities is bounded by the product above. At \(D<d\le X^{1/3}\) use eligibility and Brun–Titchmarsh with a Rankin factor \(D^{-\xi}\); this dominates the entire absolute product since \(\xi\log D\asymp\log\log X/\log z\). At \(d>X^{1/3}\) retain the single progression (all failures divide \(p-1\)), giving relative incidence \(O(\log X/d)\) for \(d=O(X)\), then the still stronger Rankin bound. Model terms beyond \(D\), including those with \(q>2X\), obey the same product majorant. Thus the arithmetic and model complex moments at \((1+i\omega)t\) differ by \(o(z^{-M})\) in absolute value, for every fixed \(M\), uniformly on this frequency band. The same proof handles real compactly supported interface score perturbations \(\lambda g(q/z)\): all occupied scores remain nonnegative for large \(z\) and the coefficient domination only changes by a bounded factor. Since \(e^{K(t)}\ge1\), these comparisons apply at once to normalized tilted laws.

## Microscopic local limit in the broad interface, including beta equals one

Euler's broad-interface localization gives the model tilt occupancy \(f(x)\) on compact \(x=q/z\) intervals, and the contribution of the tails of these \(x\) intervals to the tilted mean, divided by \(z\), tends to zero. As \(\sup_q w_q=O(\log z)\), the same truncation bounds variance tails relative to \(z\log z\). On compact \(x\) intervals, \(w_q/(e^{-\beta}\log z)\to1\); therefore
\[
 K''(t)\sim e^{-2\beta} z\log z\int_0^\infty f(x)(1-f(x))\,dx
           = e^{-2\beta} z\log z/m .
\]
For the last identity use \(-x f'=m f(1-f)\), integrate by parts and use \(\int f=1\) and \(m>1\). The maximal summand weight is \(O(\log z)\), so Lindeberg gives a normal limit under the tilt and the stated \(s_t\).

For bounded Fourier frequencies \(\omega\), the same pairwise sine estimate as the fixed-exponent prefactor theorem handles aliases. The saddle-unit score is
\[
 tw_q=t e^{-\beta}
   [\,\log z+(1-\beta)\log x+
       (\beta^2/2-\beta)(\log x)^2/\log z+
        O((\log z)^{-2})\,]
\]
on compact \(x\) intervals. If \(\beta\ne1\), scores on two well-chosen separated subintervals differ by a bounded amount separated from zero. If \(\beta=1\), use distinct positive \(\log x\)'s: the first derivative term vanishes but the quadratic term gives differences comparable to \(1/\log z\). Choose the intervals close enough for a fixed frequency cap \(A\) that the phase difference is at most \(\pi\). Pair \(\asymp z/\log z\) primes across the two intervals; both occupancies are bounded away from zero and one. Their paired sine squares give the uniform medium-frequency bound \(\exp(-c_A z\omega^2/\log^3 z)\), valid from \(c/\log z\) to \(A\). This is negligible even in the worst \(\beta=1\) alias region. Below \(c/\log z\), each score is of order \(\log z\) with small phase, giving \(\exp(-c z\log z\,\omega^2)\).

Fourier inversion with band-limited tests, the small-frequency CLT, the medium-frequency decay, and the arithmetic complex comparison now give the flat local limit for \(T=t(B_\alpha-u)\):
\[
        s_t\,\Pr_{X,t}(T\in dx)\ \xrightarrow{\rm vague}\
                                       (2\pi)^{-1/2}\,dx .
\]
A translated band-limited majorant gives the uniform unit-interval bound, exactly as in the fixed-exponent proof. Undoing the tilt against \(e^{-x}{\bf1}_{x\ge y}\) proves the prefactor and exponential overshoot. The arithmetic tilt's interface-count concentration follows from the bounded score perturbation comparison with the model, with discrepancy probabilities \(\exp(-\Omega(z/\log z))\). Undoing the tilt for the hard event loses only the polynomial factor \(s_t\) by the displayed local limit, so the same interface persists in hard conditioning.
