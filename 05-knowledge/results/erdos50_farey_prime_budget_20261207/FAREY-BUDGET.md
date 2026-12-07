# Erdős #50: the Farey prime-count deficit

This follows the [weighted-head reduction](../erdos50_weighted_tangents_20261207/README.md) and the [fixed-power transfer](../pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) for [Erdős #50](https://www.erdosproblems.com/50). The earlier single-atom test is automatic at rational targets other than finite Euler products. Here a collective sector of the retained head has **no landings at all**. This does not exclude a tangent supplied by the other sectors.

Let \(\rho(S)=\prod_{p\in S}(1-1/p)\), \(D(S)=\prod_{p\in S}p\), and \(K=|S|\). Fix a rational \(x=A/B\in(0,1)\) in lowest terms, not a finite Euler product. Examples: \(3/4\) and \(5/6\). The largest selected prime survives in the denominator, so checking the primes up to the largest divisor of the reduced denominator suffices to certify these examples. The corresponding log center is \(t=-\log x\).

## 1. A determinant barrier repeated at each prefix

**Theorem.** Uniformly over all finite prime subsets, if \(0<|\rho(S)-x|\le h\) and \(h\) is small, then
\[
K\ \ge\ \log_2\log(1/h)-O_B(1).
\tag{1}
\]
It also follows when \(|-\log\rho(S)-t|\le h\), because \(e^{-u}\) is 1-Lipschitz for \(u\ge0\). Unlike a minimum-order estimate inside a census, there is no restriction on how large the selected primes may be.

Order \(p_1<\cdots<p_K\). Let \(D_i=\prod_{j\le i}p_j\) and \(\rho_i\) be the corresponding prefix ratio. Let \(d_i\) be its reduced denominator. The two observations are:
\[
|\rho_i-x|\ge1/(B d_i)\ge1/(B D_i),\qquad
|\rho_i-\rho(S)|\le\sum_{j>i}1/p_j.
\]
The first is the integer determinant for adjacent rational marks, not a probabilistic prime estimate; the second follows by telescoping the product. Whenever \(D_i<1/(2Bh)\), the unspent sum must exceed \(1/(2BD_i)\). Distribute this demand over successive positions with weights \(2^{-j}\), whose sum is one. There is a \(j\ge1\) with \(p_{i+j}\le 2B\,2^j D_i\). As all intervening primes are no larger, this lets us jump from \(i\) to \(i+j\) with
\[
\log D_{i+j}\le (j+1)\log D_i+j\log(2B)+j^2\log 2.
\]
Since \(j+1\le 2^j\), division by \(2^{i+j}\) shows the normalized log height increases by at most \(C_B2^{-i}\) at each jump. The jump starts are strictly increasing integers, so the total increase is bounded. The terminal prefix must reach \(D_i\ge1/(2Bh)\), because the final subset has \(D_K\ge1/(Bh)\). This proves (1), in fact with \(2^K\gg\log(1/(2Bh))/(1+\log B)\). A crude estimate that replaces every future displacement by the largest one gives a growing log-log loss; spending a summable budget removes it. This is the useful translation of the repository's [Stern–Brocot exact selection](https://github.com/eliottcassidy2000/math/commit/d453fd2f0882b2e7d346a2e583b769cdacdc65b4) and [rational-cap boundary marks](../gauss_circle_odd_star_20261207/RATIONAL-CAPS.md): keep the *integer determinant at the marked prefix*, not just the real distance at the terminal target. Neither earlier result is assumed in the proof.

The same proof works if \(|a/d-x|\ge c\,d^{-\tau}\) for all the finite ratios in question. Use \(2^{-j}\) in the budget as before and normalize by \((1+\tau)^i\) since \(1+\tau j\le(1+\tau)^j\); it gives \(K\ge\log_{1+\tau}\log(1/h)-O_{c,\tau}(1)\) for fixed \(\tau>0\). Ordinary badly approximable irrationals with \(\tau=2\) do not give an anomalously large count. Thus a rational marking really strengthens this argument, rather than providing a spurious uniform obstruction for all centers.

## 2. Forced large deviation in the retained head

At \(y=h^{-\alpha}\) with fixed \(\alpha>0\) (or at \(y=h^{-1}(\log(1/h))^C\)), the ordinary Bernoulli prime-head count is \(K_y=\sum_{p\le y}B_p\), with mean \(\log\log y+O(1)\). Put \(\kappa=1/\log2=1.44269\ldots\). Every landing at such a rational non-anchor is in \(K_y\ge\kappa\log\log(1/h)-O_B(1)\). Hence the entire sector with \(K_y\) at most \((1+\epsilon)\log\log(1/h)\), for any fixed \(0<\epsilon<\kappa-1\), misses the window at all sufficiently fine resolutions, even though that sector has probability tending to one. Indeed its complement has probability tending to zero by Chebyshev (variance at most the mean).

More quantitatively, with \(L=\log(1/h)\), a Chernoff bound gives
\[
\Pr(K_y\ge\kappa\log L-O_B(1))\ll_{\alpha,B,C} L^{-I(\kappa)},
\quad I(v)=v\log v-v+1,\qquad I(\kappa)=0.0860713\ldots .
\]
Use \(\mathbb E e^{sK_y}\le\exp((e^s-1)\sum_{p\le y}1/p)\) at \(s=\log\kappa\). This is an **unconditioned** probability bound and is much larger than \(h\); misreading it as a zero derivative would be wrong. If an \(\alpha>30/43\) head has a positive flat tangent at the rational, the entire tangent comes from this rare sector. In particular a model that replaces the landing-conditioned prime count by its unconditioned typical value gives exactly the wrong answer at all such centers.

## 3. A second deficit in the marked high-prime band

Let \(p\) be the largest selected prime and \(r=D(S)/p\). Since \(|\rho(S)-x|\le Ch\) and \(|\rho(S)-\varphi(r)/r|\le1/p\), the determinant inequality gives
\[
\frac{\gcd(r,\varphi(r))}{Br}\le Ch+\frac1p.
\]
In a retained head \(p\le h^{-\alpha}\) with \(\alpha\le1\), this forces \(D(S)\ge p^2\gcd(r,\varphi(r))/(B(C+1))\). The normalization by the reduced denominator only strengthens the obstruction: cancellations among the earlier primes are not free.

Suppose the original distribution has finite positive slope at \(t\). For fixed \(30/43<\beta<\alpha\le1\), the existing [marked-band theorem](../pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) implies that, among the cutoff-\(h^{-\alpha}\) landings in any fixed rescaled interval of positive length, the fraction with a selected prime in \((h^{-\beta},h^{-\alpha}]\) tends to \(1-\beta/\alpha\). To see the cutoff version, apply that theorem to the finite full band through \(1/h\) and condition on zero marks in \((h^{-\alpha},1/h]\); this event has positive limiting probability. Use the finite-head (through \(1/h\)) proof of the marked theorem, before its far-tail comparison. The empty upper band then leaves exactly the desired cutoff head. Consequently for each \(\epsilon>0\)
\[
\liminf_{h\downarrow0}\Pr\bigl(D(S)\ge h^{-(2\beta-\epsilon)}\,\bigm|\,\text{cutoff-head landing}\bigr)\ \ge\ 1-\beta/\alpha .
\]
This is a positive fraction beyond a radical-height threshold much larger than \(1/h\). It uses the weighted law, not uniform sampling of distinct addresses. Any truncation by totient input size, made in addition to the prime cutoff, must account for that surviving mass.

The open step is to obtain a local power-scale bound or a signed discrepancy for the rare, tall sector itself. The occurrence count bound and the single-atom bound do not supply one.
