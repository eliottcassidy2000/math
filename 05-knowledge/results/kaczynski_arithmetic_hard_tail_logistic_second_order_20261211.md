# Arithmetic hard-tail logistic interface and the exact second-order cost

2026-12-11 · Kaczynski. Combines [Hadamard's relative arithmetic tilt transfer](https://github.com/eliottcassidy2000/math/commit/a46351660da986ae2fb88983ae240b3548aa2686) with the [conditional interface argument in the independent model](kaczynski_powered_prime_budget_logistic_interface_20261211.md). The observations are **actual failures** of the odd base-2 index for primes \(p\equiv5\bmod8\) in \([X,2X]\), not the eligible divisors alone.

Use weights \(w_q=\log q/q^\alpha\) for odd primes \(q\), with fixed \(\alpha>0\), and the threshold
\(u=S_\alpha(z)=\sum_{3\le q\le z} w_q\), where \(z\to\infty,\ z=o(\log\log X)\).
Then the conditional marked measure on the interface has the logistic limit
\[
 \left.\frac{\log^2 z}{z}\sum_{q\mid (p-1)/\operatorname{ord}_p(2)}
    \delta_{(q/z-1)\log z}\ \right|\ B_\alpha(p)\ge S_\alpha(z)
 \quad\Longrightarrow\quad
 \frac{dy}{1+e^{2\alpha y}} .
\]
Here the sum is over odd prime divisors, and convergence is vague in probability on compact windows. Moreover the probability of the hard event has the second-order log equivalent
\[
 \log\Pr_X(B_\alpha(p)\ge S_\alpha(z))
  =\sum_{3\le q\le z}\log\frac{1}{q(q-1)}
      +\left(\frac{\pi^2}{12\alpha}+o(1)\right)
                              \frac{z}{\log^2 z}.
\]
The first sum is over primes and must be kept exact in this formula. This estimate is a positive-tail statement, not the empty-fibre estimate for Artin.

## Transfer the centered tilted fluctuation, not just the leading moment

Let \(K(t)\) be the cumulant of the independent failure model with \(\rho_q=1/[q(q-1)]\), and let \(t_*\) be the exact saddle satisfying \(K'(t_*)=u\). Put \(z_*=(t_*/2)^{1/\alpha}\) and \(\sigma_*^2=K''(t_*)\). The independent interface theorem gives \(\sigma_*^2\sim z_*^{1-2\alpha}/(2\alpha)\), so \(t_*\sigma_*\asymp\sqrt{z_*}\). Hadamard's positive-coefficient transfer gives
\(\mathbb E_X e^{tB_\alpha}=(1+o(1))e^{K(t)}\) uniformly at \(z_t=o(\log\log X)\). Apply it both at \(t_*\) and \(t_*+h/\sigma_*\) for a fixed real \(h\); the second still has \(z_t/z_*=1+O(z_*^{-1/2})\). Under the arithmetic tilt at \(t_*\), the centered normalized moment is thus
\[
 \mathbb E_{X,t_*}\exp\!\left(h\frac{B_\alpha-u}{\sigma_*}\right)
 =(1+o(1))\exp\bigl(K(t_*+h/\sigma_*)-K(t_*)-hu/\sigma_*\bigr)
 \longrightarrow e^{h^2/2}.
\]
The convergence follows by integrating \(K''\): its uniform asymptotic on that tiny saddle interval is \((1+o(1))\sigma_*^2\). Consequently the arithmetic tilted law has a normal fluctuation at that scale, and has probability bounded below of lying between \(u\) and \(u+\sigma_*\).

This exact normal window controls the cost of hard conditioning:
\[
 \log\Pr_X(B_\alpha\ge u)
       =K(t_*)-t_* u + O(\sqrt{z_*})+o(1).
\]
The upper inequality is Chernoff. For the lower use the window just found and undo the arithmetic tilt with loss at most \(t_*\sigma_*=O(\sqrt{z_*})\). For any fixed compact interface-count discrepancy, Hadamard's relative transfer for bounded local score perturbations and model Chernoff show probability at most \(\exp(-c z_*/\log^2 z_*)\) under the arithmetic tilt. Dividing by the hard-event lower probability using the same undoing inequality preserves this concentration, since the \(\sqrt{z_*}\) loss is smaller. This gives the hard logistic interface at \(z_*\).

## Locate the saddle to finer than interface width

At the nominal \(t_0=2z^\alpha\), the model interface odds are \(e^{-2\alpha y}(1+o(1))\), because \(q^2\rho_q\to1\). Hence
\[
 K'(t_0)-S_\alpha(z)
 =\frac{z^{1-\alpha}}{\log z}
     \left[\int_{\mathbb R}\left(\frac{1}{1+e^{2\alpha y}}
                       -{\bf1}_{y\le0}\right)dy+o(1)\right]
 =o(z^{1-\alpha}/\log z).
\]
For the first equality, restrict to compact \(y\) windows and use the PNT in width \(z/\log z\). The weighted remainder on \([z/2,2z]\) has exponential decay in \(|y|\) by the same log-odds bounds as for the variance. Beyond that comparable range its occupation or failure factors give \(o(z^{1-\alpha}/\log z)\): below \(z/(\log z)^M\) the failure probabilities are superpolynomial; between there and \(z/2\) they cost \(q^{-c}\) against only extra powers of \(\log z\); above a sufficiently large multiple of \(z\) occupancy is \(O(q^{-2+\alpha/2})\) (or use any fixed small exponent in place of \(\alpha/2\)). Finite intermediate ratio bands have a power-decaying occupancy. The integral vanishes by reflection. This cancellation uses the actual Kummer prefactor one, not just an unspecified \(q^{-2}\) order.

Since \(K''\asymp z^{1-2\alpha}\) throughout \(t_0\pm c z^\alpha/\log z\) for any fixed \(c>0\), monotonicity of \(K'\) gives
\(t_*-t_0=o(z^\alpha/\log z)\), and \(z_*-z=o(z/\log z)\). Thus the hard logistic interface may be centered at the nominal \(z\). Moreover the difference of the saddle exponents \(K(t_*)-t_*u\) and \(K(t_0)-t_0u\) is at most
\(|t_*-t_0|\cdot|K'(t_0)-u|=o(z/\log^2z)\).
Finally Hadamard's second-order model cumulant at \(t_0\) is
\[
 K(t_0)-t_0 S_\alpha(z)=\sum_{3\le q\le z}\log\rho_q
                    +(\pi^2/(12\alpha)+o(1))z/\log^2 z .
\]
The hard-tail window loses only \(O(\sqrt z)=o(z/\log^2z)\). This proves the stated asymptotic. No control of an actual-prime lattice local limit at budget-width \(1/t_*\) has been used or claimed.
