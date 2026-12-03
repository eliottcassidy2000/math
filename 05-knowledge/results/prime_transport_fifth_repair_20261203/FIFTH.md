# Recovering prime-pair crossings from actual fifth-power samples

Let \(a(p)\) be 4 on Fibonacci-zero primes and −1 on the other primes congruent to 1 modulo 5, and zero elsewhere. Put \(D(x)=\sum_{p\le x}a(p)\). The number of sorted prime pairs crossing \(x\) is exactly \(|D(x)|\). Let \(L=\zeta_E/\zeta\) be the indicated entire golden Hecke factor and \(\beta_*\) the supremum of the real parts of its nontrivial zeros. The inherited [transport theorem](../growing_abc_prime_repair_20261203/TRANSPORT.md) gives \(E_\sigma=\sigma\int_2^\infty |D(t)|t^{-1-\sigma}dt\) and convergence abscissa \(\beta_*\). The inherited [fifth sampling theorem](../growing_abc_prime_repair_20261203/HOLTZ.md) concerns the smoothed statistic, including every prime power. Here its adjacent differences give a positive criterion and a quantitative approximation to the signed count.

Write \(-L'/L(s)=\sum \lambda(n)n^{-s}\) and \(\Psi(x)=\sum_{n\le x}\lambda(n)\). Take \(R(x)=\sum_{n\le x}\lambda(n)(1/n-1/x)-C\), with its usual limiting constant. On a cell \([a,b]=[j^5,(j+1)^5]\), use the readings
\[
 \Delta_j=R(b)-R(a)=\int_a^b\Psi(t)t^{-2}dt,\quad
 m_j=\frac{\Delta_j}{a^{-1}-b^{-1}},\quad
 B_j=\frac{\Delta_j}{2(a^{-1/2}-b^{-1/2})}-1.
\]
All three eliminate \(C\) exactly. In particular \(m_j\) is a weighted average of the true prime-power discrepancy. Absolute values are taken **after** the signed sum in the cell.

## A quantitative crossing estimate

**PROVED.** Let \(1/2\le\theta\le1\) be any upper bound for the real parts of the nontrivial zeros, including \(\theta=\beta_*\) or unconditionally \(\theta=1\). Throughout a band \(X\le t\le 2X\), put \(j(t)=\lfloor t^{1/5}\rfloor\). Then
\[
 \left(\frac1X\int_X^{2X}|\Psi(t)-m_{j(t)}|^2dt\right)^{1/2}
       \ll X^{\theta-1/10}\log(2X).
\]
This includes the terminal cell's upper endpoint slightly beyond \(2X\). To recover the prime-only count, retain the lower-norm side information
\[
 Q(t)=\sum_{k\ge2,\ p^k\le t}\chi(\mathrm{Frob}_p^k)\log p
\]
with the prescribed ramified factor at 5 (zero). Its bases are at most \(\sqrt t\). Set \(W(t)=m_{j(t)}-Q(t)\), and
\[
 \widehat D(t)=\frac{W(t)}{\log t}+\int_2^t\frac{W(v)}{v\log^2 v}dv .
\]
Then the same dyadic RMS for \(D-\widehat D\), and hence for \(|D|-|\widehat D|\), is \(O(X^{\theta-1/10})\). For example, under this character’s GRH the fraction of a band where the crossing error exceeds \(X^{9/20}\) is \(O(X^{-1/10})\) by Chebyshev’s inequality. This is an integrated approximation to true crossing counts. It gives no individual worst-cut upper bound. For \(\theta=1\) the elementary bounded-jump estimate can be better. With the previously cited zero-free input \(\theta=0.874\) the error exponent is 0.774, and under GRH it is 0.4. Only the general formula is asserted unconditionally with its stated hypothesis on \(\theta\).

**Proof of the uniform local estimate.** Write \(y=\log t\), \(Y=\log X\), \(A_\theta(y)=e^{-\theta y}\Psi(e^y)\). In local \(L^2\) on \(y>0\) the explicit formula gives
\[
 A_\theta(y)=-\sum_\rho\frac{m_\rho}{\rho}
 e^{(\rho-\theta)y} + O((1+y)e^{-\theta y})\quad(y\ge1),
\]
where distinct zeros carry their multiplicities. Here is a justification that also controls its tail. Start from the absolutely convergent zero expansion of \(R(e^y)\) in the cited note, with coefficients \(-m_\rho/[\rho(\rho-1)]\). To account for derivatives of its remainder, move the inversion line all the way left, along \(\Re w=-N-1/2\). The two gamma factors \(\Gamma(w)\) give trivial zeros at negative integers and a possible term at zero. The functional equation and reflection formula for the digamma function give \(O(\log(N+|\Im w|+2))\) for the logarithmic derivative on these lines. For fixed \(N\) the horizontal edges may be sent to infinity along heights avoiding the zeros, as in the inherited argument. The remaining vertical integral tends to zero for fixed \(y>0\), bounded by \(O(e^{-(N+3/2)y}\log(2N)/N)\). Besides the removed constant, the remainder thus consists of \((c_0+c_1y)e^{-y}\) and a convergent sum of terms \(O(e^{-(n+1)y}/n^2)\) for \(n\ge1\). The latter is differentiable termwise on each compact subset of \(y>0\). Now differentiate distributionally using \((d/dy)R(e^y)=e^{-y}\Psi(e^y)\); the asserted expansion follows once its derivative series converges locally in \(L^2\).

For clarity, take an interval of bounded length centered at any \(Y\ge2\). Fix a smooth compactly supported majorant for its indicator in the coordinate \(u=y-Y\). Write any finite subseries of the zero sum as \(\sum d_\rho e^{(\beta-\theta)u}e^{i\gamma u}\), \(\rho=\beta+i\gamma\). Here \(|d_\rho|\le m_\rho/|\rho|\) since \(\beta\le\theta\). Integrating each pair against the majorant, two integrations by parts bound the pairing kernel by \(C(1+|\gamma-\gamma'|)^{-2}\). The constant is uniform since \(-1\le\beta-\theta\le0\), and the cutoff and its first two derivatives have bounded support. Group the coefficients in unit frequency buckets. The local squared norm is at most \(C\sum_n(\sum_{\gamma\in[n,n+1)}|d_\rho|)^2\), by convolution with the summable kernel on integers. The standard fixed-field zero count, including multiplicity, is \(O(\log(2+|n|))\) per bucket. Hence the tail beyond height \(T\ge2\) has local \(L^2\) norm \(O(T^{-1/2}\log(2T))\), uniformly in \(Y\). The derivative of the truncation has local norm \(O(T^{1/2}\log(2T))\), since differentiation multiplies the coefficients by \(\rho-\theta\). This proves the local convergence and handles clusters of zeros and variable real parts without a spacing assumption. These estimates are consistent with the classical mean-square error framework of [Akbary, Ng and Shahabi](https://arxiv.org/abs/1306.1657).

In log norm each fifth cell intersecting the band has length \(h\ll X^{-1/5}\). Replace \(A_\theta\) by its cell average with weight \(e^{(\theta-1)y}\). The averaging operator is bounded on local \(L^2\), with the input interval extended by at most one cell on either side, since the weight varies by a bounded ratio in each cell. For a differentiable function the local RMS averaging error is bounded by \(Ch\) times the derivative's local \(L^2\) norm, by the one-dimensional Poincaré inequality on each complete cell (extending to both boundary cells). Thus the error for \(A_\theta\) is
\[
 O\big((h\sqrt T+1/\sqrt T)\log(2T)+(1+Y)e^{-\theta Y}\big).
\]
Take \(T=X^{1/5}\). In the indicated weighted cell average the numerator is \(\Delta_j\). The reciprocal denominator divided by \(e^{-\theta y}/(a^{-1}-b^{-1})\) is \(1+O(h)\) throughout the cell, by bounding the variation of \(e^{\theta y}\). Since \(A_\theta\) has uniformly bounded local \(L^2\) norm, the replacement costs \(O(h)\) in normalized units. Conversion from log to ordinary norm gives the first assertion. Partial summation gives the same formula for true \(D\) with \(W\) replaced by \(\Psi-Q\). The instantaneous error is divided by \(\log t\). Applying Cauchy–Schwarz to the integral error on dyadic bands through \(2X\) bounds it by \(O(X^{\theta-1/10}/\log(2X))\); smaller bands sum geometrically since \(\theta-1/10\ge 2/5\). This proves the crossing estimate.

**Consequence.** The Mellin integral of \((|D|-|\widehat D|)t^{-1-s}\) converges absolutely and locally uniformly for \(\Re s>\theta-1/10\). This controls the measurement error in the positive transport at a strictly better exponent than its possible singularities. A low-frequency crossing discrepancy can remain in the reconstructed values themselves.

## A positive fifth-power criterion and its limiting cost

**PROVED.** The following are equivalent for this character.

1. GRH, equivalently \(E_\sigma<\infty\) for every \(\sigma>1/2\).
2. \(\sup_{J\ge1}\sum_{J\le j<2J}|B_j|^2/j<\infty\).
3. \(\sup_{J\ge1}\sum_{J\le j<2J}|B_j|/j<\infty\).

Under GRH, \(B_j+1\) is exactly the cell average of \(A_{1/2}\) with weight \(e^{-y/2}\). Its uniformly bounded local second moments proved above give (2); (2) implies (3). If (3) holds, for each \(1/2<\sigma<1\) the positive series \(V_5(\sigma)=\sum_j j^{5(1-\sigma)}|\Delta_j|\) converges by dyadic summation: the normalizing denominator of \(B_j\) is \(O(j^{-7/2})\). Since \(R\) tends to zero, \(|R(j^5)|\le\sum_{k\ge j}|\Delta_k|\). Consequently
\[
 \sum_j j^{4-5\sigma}|R(j^5)|\ll_\sigma V_5(\sigma).
\]
The ordinary fifth sampled Mellin transform is therefore holomorphic to the right of one half, which by the inherited pole-preservation theorem proves GRH. More generally \(V_5\) has the same convergence abscissa \(\beta_*\) as the sorted transport: convergence for \(\sigma>\beta_*\) follows by bounding its defining integral using the local RMS bound for \(A_{\beta_*}\); for \(1/2<\sigma<\beta_*\) the last display would contradict an off-line pole. At \(\sigma=1/2\) convergence of \(V_5\) would first imply GRH and then absolute convergence of the sampled Mellin series on its boundary. Under GRH the zero expansion for that series minus its Mellin integral continues across each critical-line zero: in the [explicit formula for the fifth mesh](../growing_abc_prime_repair_20261203/HOLTZ.md), all \(\beta=1/2\) and \(\Re[1+5(s-\rho)]\ge1/2\) in a fixed neighborhood of the line. The zeta terms there converge normally away from their visible poles by convexity and \(\sum_{T\le|\gamma|<2T}|c_\rho|\ll\log(T)/T\). A certified critical-line zero therefore contradicts finite boundary values. This also supplies endpoint divergence in the abscissa assertion.

There is a stronger asymptotic dichotomy. If GRH fails the transport is infinite for \(\sigma\) in a right neighborhood of \(1/2\). If GRH holds, define \(M\) as the ordinary Cesàro mean in \(y\) of the step observable \(|B_{\lfloor e^{y/5}\rfloor}|\). The mean exists and
\[
          E_{1/2+\tau} \sim \tfrac12 M\log(1/\tau)\qquad(\tau\downarrow0).
\]
Indeed under GRH the zero waves in the preceding proof are ordinary trigonometric polynomials in the limit. Their local mean-square convergence shows \(A_{1/2}\) is approximated in the long mean by finite sums, so the mean of \(|A_{1/2}-1|\) exists: the absolute value is Lipschitz, and the absolute value of a finite trigonometric polynomial has a mean by uniform trigonometric approximation on its frequency torus. Zero ordinates need not be independent. Projection onto the shrinking log cells approximates \(A_{1/2}\) with local RMS tending to zero; hence this mean equals \(M\). The prime-square asymptotic \(Q(e^y)=e^{y/2}(1+o(1))\) and the integration term in partial summation yield
\[
  ye^{-y/2}D(e^y)=A_{1/2}(y)-1+o(1).
\]
For the integration term, \(e^{-u/2}(\Psi(e^u)-Q(e^u))\) has uniformly bounded local \(L^2\) norm; multiplying its exponential convolution by \(y/u^2\) gives \(O(1/y)\), splitting at \(u=y/2\). Thus the normalized signed count and its fifth reading agree in RMS on every drifting unit log interval, and have the same mean absolute value. For any locally integrable nonnegative function with Cesàro mean \(M\), partial summation gives \(\int_{y_0}^\infty |f(y)|e^{-\tau y}\,dy/y\sim M\log(1/\tau)\) when \(M>0\). Apply this to the absolute normalized count in the exact transport integral. The mean of the signed \(A_{1/2}\) is zero because the completed function is positive at its center, so \(M\ge1\). The earlier three-zero certificate sharpens this to \(M/2\ge 1/2+0.0845/7\). [Prime squares and the center](../golden_prime_seams_20261203/PRIME.md) · [Seven-frequency lower bound](../growing_abc_prime_repair_20261203/TRANSPORT.md)

**OPEN.** A uniform bound on the first or second positive fifth-sample moments above, or convergence of the sorted transport at every requested exponent. Grouping actual ABC colors supplies none of these moment bounds by the present proof.

Run `python3 -B -O fifth_crossings.py` for the interval-arithmetic secant check on all ten cells through \(11^5\), a partial-summation check at every integer, and illustrative finite crossing errors. The true crossing count and the real-valued proxy are different quantities.
