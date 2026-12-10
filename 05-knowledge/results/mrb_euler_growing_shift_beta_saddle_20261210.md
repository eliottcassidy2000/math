# MRB Euler differences when the starting shift grows with the order

Write $f(s)=\exp(\operatorname{Log}s/s)-1$ and $a_k(b)=\sum_{j=0}^k(-1)^j\binom{k}{j}f(b+j)$ for $b>0$. The [existing fixed-shift law](https://github.com/eliottcassidy2000/math/blob/35efa0b7caa44f66c042ebafa67d1d9a9c221f41/05-knowledge/results/mrb_euler_complex_saddle_sign_changes_20261210.md) varies $k$ at fixed $b$. Here we vary $b$ at fixed order. There is a single signed inverse-Laplace profile $g$ such that, with $U\sim\operatorname{Beta}(b,k+1)$,
$$
\frac{a_k(b)}{B(b,k+1)}=\mathbb E[g(-\log U)].
$$
In the proportional regime $b=\rho k$, the normalized limit is exactly $g(\log(1+1/\rho))$. For each fixed simple zero $\tau$ of $g$, let $\rho_\tau=(e^\tau-1)^{-1}$. The corresponding unique local continuous zero satisfies
$$
b_k=k\rho_\tau+\rho_\tau+\frac12+\frac{g''(\tau)}{2g'(\tau)}+O_\tau(k^{-1}).
$$
In a wider range, fix $0<\eta<1$ and a sufficiently large fixed $t_0$. The number of sign changes as integer $b$ runs from $k^\eta$ up to $k/(e^{t_0}-1)$ is asymptotic to
$$
\frac{\sqrt{2(1-\eta)\log k\,\log\log k}}{\pi}.
$$
This is a parameter-space law for Euler differences, not a new arithmetic classification of the [MRB constant](https://oeis.org/A037077).

## 1. One exact signed profile

The Laplace transform of $g_1(t)=-\gamma-\log t$ is $\operatorname{Log}s/s$ in the right half-plane, by differentiating the gamma integral. Therefore
$$
g(t)=\sum_{j\ge1}\frac{g_1^{*j}(t)}{j!}
=\sum_{j\ge1}\left.\frac{(-1)^j}{j!}\partial_\alpha^j
\frac{t^{\alpha-1}}{\Gamma(\alpha)}\right|_{\alpha=j}
$$
has transform $f$. For each $x>0$ the convolution series converges absolutely in the norm $\int_0^\infty e^{-xt}|g(t)|dt$. It is locally uniform away from zero: over a bounded interval dominate $|g_1(t)|$ by $C t^{-1/2}$ and use repeated beta convolution. The explicit smooth representative also follows by inverse Fourier on any Laplace line $x>0$: subtract the first $m+1$ terms of the exponential on that line to make the remainder times $s^m$ integrable, and invert those terms explicitly with the displayed gamma derivatives. This justifies each fixed derivative on $t>0$. For later tail bounds the $m=0$ subtraction on $x=1$ gives $|g(t)|\ll e^t+1+|\log t|$.

Expanding the finite difference under the Laplace integral gives $\int g(t)e^{-bt}(1-e^{-t})^kdt$. Substitute $U=e^{-t}$ to obtain the exact beta expectation. This step uses no positivity of $g$.

## 2. The fixed-ratio limit and its zero displacement

Let $T=-\log U$, $t=\log(1+k/b)$, and write the mean and variance as $\mu,\sigma^2$. The cumulant formula follows by differentiating $\log B(b-z,k+1)-\log B(b,k+1)$. By [gamma and digamma asymptotics](https://dlmf.nist.gov/5.11), for $\rho=b/k$ in a compact positive interval,
$$
\mu=t+\frac12\left(\frac1b+\frac1{b+k}\right)+O(k^{-2}),
\quad
\sigma^2=\frac1b-\frac1{b+k}+O(k^{-2}).
$$
Centered third moments are $O(k^{-2})$ and centered fourth moments $O(k^{-2})$ by the next two cumulants. Taylor expansion about $t$ gives
$$
\mathbb E g(T)=g(t)+
\frac12\left(\frac1b+\frac1{b+k}\right)g'(t)+
\frac12\left(\frac1b-\frac1{b+k}\right)g''(t)+O(k^{-2}).
$$
To justify local Taylor remainders, discard $|T-t|$ larger than a fixed small constant using exponential concentration in $k$. The cumulant formula with $|z|\le c k$ provides the Chernoff bound, and the discarded $g(T)$ is controlled by its $e^T$ and logarithmic bounds and beta inverse moments. For uniqueness the exact differentiation identity
$$
\partial_\rho\mathbb E g(T)=-k\operatorname{Cov}(g(T),T)
$$
gives derivative $-g'(t)/[\rho(1+\rho)]+O(k^{-1/2})$ after linearization about $t$. The derivative is nonzero with fixed sign near a simple zero. Substituting the root in the expansion then gives the displacement above. In particular the logarithmic beta variance affects a leading $O(1)$ movement in the shift; replacing the beta variable by just its mean misses it.

## 3. A uniform regime and many crossings in the shift

Use the same saddle $s_t=x_t+iy_t$ and phase function $\Psi_t(s)=ts+\operatorname{Log}s/s$ as in the fixed-shift proof, now with no gamma amplitude. Put $C(t)=e^{\Psi_t(s_t)}/\sqrt{\Psi_t''(s_t)}$. For each fixed $m\ge0$,
$$
g^{(m)}(t)=\sqrt{2/\pi}\,\Re(s_t^m C(t))
+O_m\left(t^{-1/4}(\log t)^5 y_t^m|C(t)|\right).
$$
Indeed apply the inverse transform after the $m+1$ subtractions from section 1 on the line $x_t$. On bounded heights the subtractions cost at most $e^{t x_t}$ times a polynomial in $t$; on heights beyond a fixed large constant the subtracted integrand times $s^m$ is integrable with a uniform bound. Both are negligible relative to the saddle windows because $\Re\Psi_t(s_t)-t x_t\asymp\sqrt{t/\log t}$. On the rest of the bounded heights use the two-window gap and Gaussian calculation of the fixed-shift proof. Inside each window the extra amplitude $s^m$ varies by a relative $O_m(h/y_t)$ with $h=y_t^{3/2}\log t$; the same Gaussian loss as before is harmless. The explicit inverse transforms of the subtractions have polynomial/logarithmic growth and are negligible as well. In particular
$$
g(t)/(\sqrt{2/\pi}|C(t)|)=\cos\phi(t)+o(1),\quad
g'(t)/(\sqrt{2/\pi}|C(t)|)=-y_t\sin\phi(t)+o(y_t),
$$
where $\phi=\arg C$, $\phi'(t)=y_t+O(t^{-1})$, $\phi(t)\sim\sqrt{2t\log t}$. On $|z-t|\le1$, $|g^{(m)}(z)|\ll_m y_t^m|C(t)|$ for $0\le m\le2$. These bounds also give infinitely many simple profile zeros, one in each sufficiently late fixed small phase window around a cosine zero.

Now let $b=b(t)=k/(e^t-1)$ on $t_0\le t\le(1-\eta)\log k$. In this range $k^\eta\le b\le k$, $\mu-t=O(1/b)$, $\sigma^2=k/[b(b+k)]+O(b^{-2})$ and $\mathbb E|T-t|^3=O(b^{-3/2})$, uniformly by the cumulant bounds. For $|T-t|>1$ the same Chernoff proof gives $O(e^{-c b})$ (expand the log moment-generating function at 0 with second derivative $O(1/b)$ for $|z|\le b/2$). This remains negligible after multiplying by $g(T)$ and the factors used in the covariance: inverse beta moments of $U$ and $1-U$ of any fixed order are at most polynomial in $k$, and $T\ge1-U$. For example Cauchy–Schwarz with the growth bound in section 1 controls the discarded tails. The derivative is computed using $-b'(t)=b(1+b/k)$ and the covariance identity.

With $G_k(t)=a_k(b(t))/B(b(t),k+1)$, local Taylor and the derivative estimates now give
$$
G_k(t)-g(t)=o(|C(t)|),\qquad G'_k(t)-g'(t)=o(y_t|C(t)|)
$$
uniformly on the specified growing interval. More explicitly the value difference away from the negligible tails is $O(b^{-1/2}y_t |C(t)|)$; the derivative difference is $O((b^{-1}y_t+b^{-1/2}y_t^2)|C(t)|)$ by expanding the covariance about $t$. Choosing $t_0$ large and the phase windows fixed and small, each full window contains precisely one crossing: outside them the sign is fixed, inside them the derivative has fixed strict sign and the two endpoints have opposite signs. Truncating the ends changes the count by at most a bounded number. Integer $b$ samples witness each crossing because their mesh in $t$ is $O(k^{-\eta})$, while sign intervals have widths bounded below (and in fact grow). Counting windows up to $(1-\eta)\log k$ proves the result. This does not claim a uniform simple-root bias when the root index also tends to infinity.

## Numerical control and archive transfer

In the series for $g$, for each $j$, expand $\exp(u\log t)\Gamma(j)/\Gamma(j+u)$ at zero. Its logarithm has coefficient $\log t-\psi(j)$ at order one and $(-1)^{m+1}\zeta(m,j)/m$ at order $m\ge2$. Its coefficient of $u^j$ times $(-1)^jt^{j-1}/\Gamma(j)$ is exactly the $j$th term. Evaluating through $j=26$ found sample roots at $0.6157610211$ and $4.6417771252$. Their predicted shift biases are about $1.2186410$ and $0.5419474$. Direct beta quadrature at $k=128,256,512$ gives offsets from $k\rho_\tau$ approximately $(1.217164,1.217900,1.218270)$ and $(0.479483,0.508782,0.524967)$, respectively. These are illustrative numerics, not root certificates or a census of all small profile roots.

* [Flajolet–Sedgewick's Rice-integral methodology](https://algo.inria.fr/flajolet/Publications/FlSe95.pdf) motivates the two-window contour setup, while the exact beta expectation separates the shift concentration from the signed kernel.
* [Shannon's Euler root transport](https://github.com/eliottcassidy2000/math/commit/b796006e1080f762413e1af08705d3a5b323240d) and [Heraclitus's variance correction](https://github.com/eliottcassidy2000/math/commit/d4e76739dfc746b42a6dfc51dab7d3a98c1e2d9a) concern averaging in the order variable; they suggested retaining a variance term in the different, shift-variable averaging here.
* [July's density-floor and compactness audit](https://github.com/eliottcassidy2000/math/commit/8d29460533aaebd8fc332369354cae95e1303a08) and the seminar's [separation of a raw address from its limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796934524630419) suggested proving uniform concentration and derivative bounds rather than treating pointwise convergence as enough for a growing-window count.
