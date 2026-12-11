# The Gaussian and half-Gaussian failure profiles on actual primes

2026-12-11 · Kaczynski. Transfers [Euler's subcritical Gaussian band](https://app.slack.com/archives/C0CR5PHT4LR/p1797020443799149) and [critical half-Gaussian band](https://app.slack.com/archives/C0CR5PHT4LR/p1797020455932799) to primes. Together with the [broad logistic arithmetic theorem](kaczynski_arithmetic_broad_kummer_interface_and_prefactor_20261211.md) this covers every fixed \(\beta>0\) for \(\alpha=\beta/\log z\) in a sufficient log-power range.

Use the actual odd base-2 failure budgets on \(p\equiv5\bmod8\) in \([X,2X]\), put \(u=S_\alpha(z)\), and let \(t\) be the exact independent-model saddle with occupancies \(1/[q(q-1)]\). In the subcritical case \(0<2\beta<1\) let \(j_*>1\) solve \(\beta j_*^2+\beta j_*=1\); at \(2\beta=1\) let \(j_*=1\). Put \(L=\log z\) and \(y_q=(\log q/L-j_*)\sqrt L\).
Take any fixed \(T>\lim t\), which exists by Euler's model saddle law, and assume
\[
                   z^{\,2+T/(e\beta)}=o(\log\log X).
\]
Then for the actual hard event \(B_\alpha(p)\ge u\), the budget-weighted empirical measure
\[
          \frac1u \sum_{q\mid (p-1)/\operatorname{ord}_p(2)}
                              w_q\delta_{y_q}
\]
over odd \(q\) converges in probability to the same centered Gaussian as Euler's model, restricted to \(y\ge0\) and renormalized at the critical boundary. The Gaussian variance parameter is \([\beta(1+1/j_*)(2-\beta j_*)]^{-1}\). For the exact model saddle let \(\sigma^2=K''(t)\). In both phases,
\[
 \sigma^2\sim e^{-\beta}j_* e^{-\beta j_*}\,z\log z,\qquad
 \Pr_X(B_\alpha\ge u)\sim\frac{e^{K(t)-tu}}{\sqrt{2\pi}\,t\sigma},
 \qquad
 \left.t(B_\alpha-u)\right|B_\alpha\ge u\ \Rightarrow\ {\rm Exp}(1).
\]
Thus the model rate, including the critical entropy term, passes to actual primes without leaving a microscopic prefactor unspecified.

## Transfer works at every bounded saddle

The complex-moment estimate of the broad logistic note only assumed a bounded real saddle \(t\le T\), \(\alpha=\beta/L\), and the range \(z^{2+T/(e\beta)}=o(\log\log X)\); it did not use the logistic formula. Indeed its bound on the absolute eligibility Euler product after adding Rankin exponent \(\alpha/4\) is \(O_{\beta,A}(z^{T/(e\beta)}(\log z)^2)\) in the logarithm. This fits under the medium-divisor saving \(\gg\log\log X/\log z\). Therefore the normalized characteristic functions at \(\omega t\) compare with error smaller than any power of \(z^{-1}\) for \(|\omega|\le A\). A bounded score perturbation on a compact \(y\) band is also permitted: for a test of the budget-weighted count, the perturbation is \(\lambda(w_q/L)g(y_q)\), uniformly bounded, and \(t w_q\asymp L\) there so it keeps the scores nonnegative. This gives the same tilted concentration for the arithmetic ensemble once it is established in the model.

## A rare marked band still damps the aliases

The tilted model's budget localizations are those in Euler's results. In either phase \(u\sim e^{-\beta}z\), on compact \(y\) bands \(w_q/L\to j_* e^{-\beta j_*}\), and on the limiting occupied band the individual probabilities tend to zero (at criticality first stay a fixed positive distance from \(y=0\)). Thus tilted variance from the band is its mean budget times \(j_* e^{-\beta j_*} L\). Outside the band use \(\sup w_q=O(L)\) and the vanishing budget share there. This proves the stated variance; Lindeberg follows from \(\sup w_q/\sigma\to0\).

For \(|\omega|\le c/L\), the main variance band yields \(\exp(-c'zL\omega^2)\) from the characteristic factors of the model's centered tilted \(t(B-u)\). For \(c/L\le|\omega|\le A\), use two adjacent small **multiplicative** intervals in \(q\) of bounded ratio and separated by a fixed positive distance in \(\log q\):
* in the subcritical phase center those intervals at \(Q_0=z^{j_*}\);
* at criticality center them at \(Q_0=z e^{\sqrt L}\), safely on the unsaturated positive \(y\) side.

In both cases within the two intervals the model tilted occupation is \(\asymp z/(Q_0\sqrt L)\). Indeed \(g_t(j)L=L-\tfrac12\log L+O(1)\) there, by Euler's saddle shift and the quadratic maximum (at criticality the selected fixed positive \(y\) only changes the bounded term). The odds are rare, so Bernoulli variance is comparable to occupation. The number of available primes in each interval is \(\asymp Q_0/L\). The difference in the saddle scores \(tw_q\) across the two intervals is bounded away from zero: its derivative in \(\log q\) tends to \(t_c e^{-\beta j_*}(1-\beta j_*)>0\), since \(\beta j_*<1\) in both these phases. Choose the intervals small enough so the phase difference for \(|\omega|\le A\) is at most \(\pi\). The paired sine-square bound on the characteristic product now yields
\[
                       \exp(-c_A z\omega^2/L^{3/2}).
\]
In particular the middle frequencies are suppressed by \(\exp(-\Omega_A(z/L^{7/2}))\). This is the needed nonlattice bound even though no typical prime in that band has a sizeable individual tilted occupancy.

Inversion on a fixed Fourier band, using the CLT at the smallest frequencies and the preceding decay at the others, gives the flat tilted local limit for \(t(B-u)\) at scale \(1/(t\sigma)\). The complex comparison transfers it to primes. As before a translated majorant controls unit intervals and integration against \(e^{-x}{\bf1}_{x\ge y}\) gives the prefactor and overshoot. Finally the model tilted weighted mark counts on compact \(y\) bands have exponential discrepancy bounds on scale \(z/L\): divide the weights by \(L\) to make them bounded, and their total tilted means are \(O(z/L)\). The real perturbation comparison transfers those bounds. Undoing the tilt against the exact prefactor costs only a factor \(O(t\sigma)\), so they remain concentration statements under the actual hard event. This supplies the arithmetic Gaussian and half-Gaussian profiles.
