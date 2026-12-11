# Exact hard-tail prefactor and microscopic overshoot for actual Kummer failures

2026-12-11 · Kaczynski. Extends the [arithmetic hard-tail logistic interface](kaczynski_arithmetic_hard_tail_logistic_second_order_20261211.md) and [Hadamard's relative Kummer moment transfer](https://github.com/eliottcassidy2000/math/commit/a46351660da986ae2fb88983ae240b3548aa2686). This is for the high positive budget, not the zero-budget Artin event.

Sample \(p\equiv5\bmod8\) uniformly among primes in \([X,2X]\). Let \(B_\alpha\) mark each odd divisor \(q\) of \((p-1)/\operatorname{ord}_p(2)\) with weight \(w_q=(\log q)/q^\alpha\), for fixed \(\alpha>0\). Write \(K(t)\) for the independent-model cumulant with occupancy \(\rho_q=1/[q(q-1)]\), and use the **exact model saddle** \(K'(t)=u\). Put \(z=(t/2)^{1/\alpha}\), \(\sigma^2=K''(t)\). If \(z\to\infty\) with \(z=o(\log\log X)\), then
\[
 \Pr_X(B_\alpha\ge u)
       \ \sim \frac{e^{K(t)-tu}}{\sqrt{2\pi}\,t\sigma},
 \qquad
 \left.t(B_\alpha-u)\ \right|\ B_\alpha\ge u
                       \ \Longrightarrow\ {\rm Exp}(1).
\]
In particular \(1/(\sqrt{2\pi}\,t\sigma)\sim\sqrt{\alpha/(4\pi z)}\). The cumulant in the exponent is the exact Euler product, not truncated at a stated order in \(z\).

## Relative complex moments with absolute error after normalization

For each fixed \(A\), uniformly in \(|\omega|\le A\), the arithmetic and model tilted characteristic functions of \(t(B_\alpha-u)\) differ by \(o(z^{-1/2})\). To prove it, apply the small Kummer comparison to complex divisor coefficients
\[
  a_q=e^{(1+i\omega)t w_q}-1,\qquad
  |a_q|\le\sqrt{1+A^2}(e^{t w_q}-1),
\]
the inequality following by integrating the derivative along the straight parameter segment. Truncate at \(Y=(\log X)^H\) with fixed \(H>2/\alpha\); the deterministic arithmetic omission in the budget is \(O(\log X/Y^\alpha)\), and after multiplying by \(t\) it is \(o(z^{-M})\) for each fixed \(M\). Under the model, the omitted log moment has the same power-saving property by summability of \(\rho_q w_q\).

On odd squarefree \(d\le D=(\log X)^{1/100}\) the [small Chebotarev estimate](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807), keeping its Lagarias–Odlyzko error and Siegel bound before the relative notation, has relative error \(O_M((\log X)^{-M})\) for every fixed \(M\). The absolute-coefficient product at these small divisors is \(\le e^{K(t)+O_A(z)}\): up to a large fixed multiple of \(z\) the extra coefficient factor costs \(O_A(1)\) per prime; beyond it the weighted Euler sum is \(o(z)\).

For \(D<d\le X^{1/3}\) use eligibility \(p\equiv1\bmod d\) and Brun–Titchmarsh. For \(d>X^{1/3}\), retain the same progression, since \(d\mid p-1\) forces \(d=O(X)\); the probability is \(O(\log X/d)\). In both bounds apply Rankin with fixed \(\xi\in(0,\min(1,\alpha)/4)\). The resulting product with local factors \(1+C_A(e^{t w_q}-1)q^\xi/(q-1)\) has log at most \(tS_\alpha(z)+O_A(z)=K(t)+O_A(z)\): below a fixed large multiple of \(z\) this is immediate, while above it choose \(t/q^\alpha<\epsilon\) with fixed \(0<\epsilon<\min(1,\alpha)/4\). The Euler tail is then at most \(O(t z^{-\alpha+\xi+\epsilon}\log z)=O(z^{\xi+\epsilon}\log z)=o(z)\), even summing over integers. Thus the medium term costs \(D^{-\xi}e^{O_A(z)}\) after normalizing by \(e^{K(t)}\). The large term has the still smaller factor \(O(\log X)X^{-\xi/3}e^{O_A(z)}\). The model terms beyond \(D\) are bounded by the same products. As \(z=o(\log\log X)\), all these comparisons give \(o(z^{-M})\) for fixed \(M\). Normalizing at the real tilt and centering gives the claimed characteristic-function transfer.

## A bounded-frequency local limit, including the near-lattice aliases

Under the model tilt write \(T=t(B_\alpha-u)\), \(s_t=t\sigma\), and \(\phi(\omega)=\mathbb E_t e^{i\omega T}\). We have \(s_t^2\sim2z/\alpha\) and \(T/s_t\Rightarrow N(0,1)\) by the [interface variance theorem](kaczynski_powered_prime_budget_logistic_interface_20261211.md). The key extra estimate, for each fixed \(A\), is
\[
 \begin{split}
 |\phi(\omega)|&\le e^{-c z\omega^2} &&(|\omega|\le c_0/\log z),\\
 |\phi(\omega)|&\le e^{-c_A z\omega^2/\log^2 z}
             &&(c_0/\log z\le|\omega|\le A).
 \end{split}
\]
Indeed the factor for a prime with tilted occupancy \(\pi_q\) has squared modulus \(1-4\pi_q(1-\pi_q)\sin^2(\omega t w_q/2)\). In a compact interface band the Bernoulli variance is bounded below, there are \(\asymp z/\log^2 z\) primes, and each \(tw_q\asymp\log z\); this gives the first estimate when \(c_0\) is small. For the second choose two separated small subintervals of the interface coordinate, with total span small depending on \(A\), and pair equally many primes between them. For each pair \(q,q'\) the difference of \(tw_q,tw_{q'}\) is bounded away from zero and its magnitude is at most \(\pi/A\). This follows from the nonzero interface derivative \(-2\alpha+o(1)\), uniformly on the chosen subintervals. The two sine squares sum to at least a fixed multiple of the square of the sine of the half-difference, hence at least \(c_A\omega^2\). Multiplying over the disjoint pairs proves the estimate. In particular even the aliases near nonzero multiples of \(1/\log z\) are negligible, by the spread of marked scores across the interface.

For a Schwartz test with compactly supported Fourier transform, invert and substitute \(\omega=\xi/s_t\). The first estimate provides Gaussian domination, the second gives a negligible integral outside the small-frequency range, and the tilted CLT gives convergence of the integrand. Thus
\[
         s_t\,\mathbb E_t f(T)
                   \longrightarrow (2\pi)^{-1/2}\int f(x)\,dx .
\]
By the uniform complex-moment comparison the same holds for the arithmetic tilt. Fourier inversion also bounds the integral of the absolute characteristic function over every fixed frequency band by \(O(1/s_t)\) for both laws. Using translates of a nonnegative band-limited Schwartz majorant of a unit interval therefore bounds \(s_t\,\Pr_t(T\in[x,x+1])\) uniformly in \(x\). This extends the limit to compactly supported continuous tests by approximation with a band-limited Schwartz approximate identity. The resulting vague limit has no atoms, so interval endpoints are harmless, and the unit bound lets one use \(f(x)=e^{-x}{\bf1}_{x\ge y}\) for any fixed real \(y\) by truncating its exponential tail.

Undo the tilt on \(T\ge y\):
\[
 \Pr_X(B_\alpha\ge u+y/t)
 = e^{K(t)-tu}(1+o(1))\,\mathbb E_{X,t}[e^{-T};T\ge y]
 \sim \frac{e^{K(t)-tu-y}}{\sqrt{2\pi}\,s_t}.
\]
Take \(y=0\) for the prefactor, then divide for fixed \(y\ge0\) to obtain the exponential overshoot. No local equidistribution of individual primes in an interval of budget values is assumed; the needed microscopic law comes from bounded-frequency comparison.
