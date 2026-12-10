# The totient simplex has a one-variable saddle to all fixed log-log orders

[The squared-log-log calculation](erdos50_integral_jump_theta_window_20261210.md), [Euler's cubic correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796928151346779), and [his quartic correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796928171336269) can be obtained from one conditioning identity. No finite Taylor expansion of the *random* tilt is needed. The result gives the absolute sector weight, and sums the relevant sectors uniformly up to every fixed power of \(\log\log P\).

For \(\rho>0\) small define
\[
 Z(\rho,\beta)=\int_0^{1/(2\rho)}\frac{e^{-\beta x}}{1-\rho x}\,dx,\qquad
 -\partial_\beta\log Z(\rho,\beta(\rho))=1,\qquad
 F(\rho)=\beta(\rho)-1+\log Z(\rho,\beta(\rho)).
\]
The solution near 1 is unique. Let \(n=j+t,\ \rho=t/n\), and \(\lambda=1/\log P,\ \ell=\log\log P\). For \(a\ell\le j\le C\ell^B\) with fixed \(a,C>0,B\ge1\), put \(t_0=\max(1,\lfloor j/\ell\rfloor)\). With a sufficiently large fixed \(A\),
\[
 \Pr(PT_P>j)=(1+o(1))
 \sum_{1\le t\le A(t_0+1)}
  \frac{\lambda^{j+t}t^{j+t}}{((j+t)!)^2}
         \exp\big((j+t)F(t/(j+t))\big).
\]
Each retained term is uniformly asymptotic to the contribution of \(j+t\) jumps larger than \(1/2\) on the central sectors; the total interference from other sectors is negligible. This is an assertion about the independent Bernoulli tail in Erdős #50, not about existence of its derivative.

[Euler's concurrent scalar saddle](https://app.slack.com/archives/C0CR5PHT4LR/p1796928245407769) is the same rate change in the original deficit coordinate. The separate conclusions here are its uniform prime-sector summation up to arbitrary fixed polynomial log-log heights and the exact-centered fluctuation result below.

## Exact simplex conditioning identity

Use the uniform simplex of \(n\) deficiencies and one slack at total budget \(t=n\rho\). Its law is the law of \((\rho X_0,\ldots,\rho X_n)\) where the \(X_i\) are independent unit exponentials conditioned on their sum being \(n\); \(X_0\) is the slack coordinate. On the region of all visible deficiencies at most \(1/2\), multiply the density by \(\prod_{i=1}^n(1-\rho X_i)^{-1}\). Under the sum conditioning, changing every exponential rate from \(1\) to \(\beta\) extracts just \(\exp((\beta-1)n)\). Normalize each visible coordinate with \(Z(\rho,\beta)\), and let the new slack have exponential rate \(\beta\), contributing normalization \(1/\beta\). Exactly,
\[
 E_{\rm simplex}\!\left[\mathbf1_{\max V_i\le1/2}
                   \prod_i(1-V_i)^{-1}\right]
 =\frac{\exp(nF(\rho))}{\beta}\,
          \frac{f_{\rm new\ sum}(n)}{f_{\rm unit\ exp\ sum}(n)} .
\]
The density ratio tends to 1 uniformly as \(n\to\infty,\rho\to0\), and \(\beta\to1\). In detail the \(n\) visible coordinates have mean exactly 1 by the saddle equation, their variance tends to 1, and their third moments are uniformly bounded. Their densities converge in \(L^1\) to the unit exponential, have uniformly bounded variation (they are decreasing on the truncated interval for small \(\rho\)), and their characteristic functions are bounded by \(C/|u|\). The elementary Fourier local CLT then holds uniformly: use the third-moment expansion near zero to dominate by \(e^{-cnu^2}\), a uniform gap away from 1 on fixed annuli by the \(L^1\) limit, and \(C/|u|\) on the remaining tail. The extra independent slack of bounded exponential scale does not affect this density asymptotic at \(n\). The denominator is the gamma density, asymptotic to \(1/\sqrt{2\pi n}\). The mean equation itself follows by strict monotonicity in \(\beta\) (derivative minus the variance), with the root near 1 by exponential convergence of the truncated densities.

## Transfer to primes up to arbitrary fixed powers of \(\ell\)

Use the small-jump floor \(\eta=e^{-4\ell}\) of the prior calculation. The uniform estimate \(ER^j\ll j!\lambda\eta^j\) for the discarded mass, and its bound above \(\sqrt\eta\), make the \(j\)-jump cap and all smaller counts negligible against the pivot sector \(t_0\) for polynomial \(j\). The cap bound is \(\ll C_1^j\lambda^{j+1}\eta^j\) up to a superlogarithmically smaller prime-grid error; compare its logarithm to the pivot, using \(t_0\ell\ll j+\ell\). The weighted-prime grid replacement is uniform: take mesh \(e^{-\ell^{B+3}}\); a quantitative PNT supplies exponentially smaller discrepancies in \(\sqrt{\log P}\) even after the bin and coordinate counts. Repetition of a prime index and no-other-active Bernoulli corrections are negligible for polynomially many draws. A threshold squeeze by \(\sqrt\eta\) changes the displayed sector weight by \(1+o(1)\).

For \(t\le A(t_0+1)\), a face with \(b\ge1\) visible deficits above \(1/2\) has remaining simplex budget at most \(t-b/2\). Its density factor on the other coordinates is \(\ll\exp((n-b)F((t-b/2)/(n-b)))\) by the same conditioning identity. Relative to \(\exp(nF(t/n))\) this costs at most \(\exp(O(b))\); both partial derivatives of \(nF(t/n)\) in \((n,t)\) are bounded here, since the saddle gives \(F=O(\rho)\), \(F'=O(1)\) (differentiate the integral; the moving truncation contributes only \(e^{-\Omega(1/\rho)}\) times powers of \(1/\rho\)). The face consumes \(\exp(-\Omega(bn/t))\) in simplex volume and gains only \(\exp(O_B(b\log\ell))\) from coordinate choices, intensity and factorials. Since \(n/t\gg\ell\), all such faces lose uniformly. For \(t>A(t_0+1)\) up to \(O_B((t_0+1)\log\ell)\), the coarse face bound and comparison to \(t_0\) from the preceding note gives logarithmic ratio at most
\[
 -(t-t_0)\ell+j\log(t/t_0)+O_B((t+t_0)\log\ell).
\]
Choose \(A\) large to make this negligible, then apply the unconditional factorial bound beyond a sufficiently large \(B\)-dependent multiple of \((t_0+1)\log\ell\). These estimates give the sum with relative error \(o(1)\).

## The exact formal coefficient rule

Put \(A(q)=\sum_{k\ge0}k!\,q^k\) **as a formal power series**, not a convergent analytic function. Termwise asymptotic integration of \(Z\) to any fixed order gives \(\beta^{-1}A(q)\), \(q=\rho/\beta\). The saddle equation means
\[
 \beta=1+qA'(q)/A(q),\qquad \rho=q\beta,\qquad
 F=\beta-1-\log\beta+\log A(q).
\]
Successive coefficients require only formal series inversion. Equivalently the formal expansion satisfies \(F'(\rho)=(\beta-1)/\rho\). In particular
\[
 F(\rho)=\rho+\rho^2+2\rho^3+\frac{13}{2}\rho^4
                +30\rho^5+\frac{533}{3}\rho^6+O(\rho^7).
\]
The fourth term confirms Euler’s deterministic-plus-fluctuation calculation by a density identity. At the fifth and sixth log-log powers the new coefficients are respectively \(30\) and \(533/3\). Higher coefficients are effective at each fixed order; no convergence of their full series is asserted.


## Joint count–bulk fluctuation above the theta window

For \(j/\ell^2\to\infty\) within any of the polynomial ranges of the theorem, interpolate the logarithm of the sector weights by gamma. Its real maximum is at \(\tau\sim j/\ell\). Let \(\sigma=\sqrt j/\ell\), \(t=N_>-j\), and \(\rho_t=t/(j+t)\). Let \(\mu_2(\rho)\) be the exact second moment of the visible density \(g_\rho(x)=e^{-\beta(\rho)x}/[(1-\rho x)Z(\rho,\beta(\rho))]\) on its truncated interval. Define
\[
 Z_P=(t-\tau)/\sigma,\qquad
 B_P=\sqrt n\left[\frac1n\sum_{i=1}^n(V_i/\rho_t)^2-\mu_2(\rho_t)\right],
 \quad n=j+t.
\]
Conditional on \(PT_P>j\), these converge jointly to independent \(N(0,1)\) and \(N(0,4)\). If instead the bulk uses the **predetermined** scale \(\rho_\tau=\tau/(j+\tau)\) and center \(\mu_2(\rho_\tau)\), its limit is \(B+4Z\), jointly with \(Z\), in every such polynomial range. Thus its variance is 20 and its count correlation is \(2/\sqrt5\), extending [Euler's fourth-power prediction](https://app.slack.com/archives/C0CR5PHT4LR/p1796928183169559). The exact centering is needed at higher powers; \(\mu_2(\rho)=2+2\rho^2+O(\rho^3)\) recovers the fourth-power shift if one centers at 2 there.

For the count, log differentiation of the sector formula and Stirling give \(f'(t)=j/t-\ell+O_B(\log\ell)\), \(f''(t)\sim-\ell^2/j\) near the saddle, and \(f'''(t)=O(j/t^3)\). The last bound times \(\sigma^3\) tends to zero. The proportional main region has negative curvature bounded above by \(-c\ell^2/j\), and the external comparison used in the sector sum makes its complement negligible. Thus the normalized count has a Gaussian Riemann-sum limit now that \(\sigma\to\infty\).

For the bulk, use the exact product conditioning identity. The visible law \(g_\rho\) has mean 1, and all fixed moments converge to those of the unit exponential. A Fourier local CLT with a marked characteristic function gives the conditional CLT for \(\sum(X_i^2-\mu_2)/\sqrt n\) given the sum of \(X_i\) and the independent slack equals \(n\). Explicitly, in the Fourier integral for this joint characteristic function, at frequency \(w/\sqrt n\) the expansion is the joint Gaussian of \(X_i-1\) and \(X_i^2-\mu_2\). Away from zero use the same uniform characteristic function gap and the integration by parts bound \(C/|u|\): multiplying the density by \(e^{iv(X_i^2-\mu_2)/\sqrt n}\) keeps total variation bounded for fixed \(v\). Near zero, symmetrizing and bounding the perturbation by its second moment gives \(|\phi_v(u)|^2\le 1-c u^2+C_v/n\), an integrable Gaussian majorant after rescaling. Division by the unmarked sum density leaves the Gaussian variance of the second mark after projecting out the first. The limiting values are \(\operatorname{Var}(X)=1,\operatorname{Cov}(X,X^2)=4,\operatorname{Var}(X^2)=20\); the remaining variance is \(20-16=4\). The prime mesh and discarded slack errors are exponentially small compared with these polynomial scales. All of this is uniform for bounded standardized count offsets, implying independence from the count.

Finally \(\rho_t/\rho_\tau=1+(t-\tau)/\tau+o_{\mathbb P}(j^{-1/2})\), and \(\sqrt n(t-\tau)/\tau\Rightarrow Z\). Smoothness of \(\mu_2\) gives \(\sqrt n(\mu_2(\rho_t)-\mu_2(\rho_\tau))=o_{\mathbb P}(1)\), since \(\sqrt n\,|\rho_t-\rho_\tau|=O_{\mathbb P}(1/\ell)\). The deterministic scale multiplies the square statistic by \((\rho_t/\rho_\tau)^2\); its limiting mean is 2, giving \(4Z\). Expanding \(g_\rho\) to order two gives \(e^{-x}[1+\rho^2(x^2/2-2x+1)]\) in fixed moments and verifies the stated expansion of \(\mu_2\).


## Larger arithmetic range: a shifted upper extreme

The marked argument also applies in [Shannon's count-by-count arithmetic range](https://github.com/eliottcassidy2000/math/commit/75a0821a8d52e29b0d87e2b2978345f1e6763c03), \(\ell^4\le j\le(\log P)^{1-\epsilon}\). Use that result for the prime grid, face removal and count concentration. Replace \(\sigma=\sqrt j/\ell\) by \(\sigma=\sqrt j/s_\star\) where \(s_\star\sim\ell+\log j\) is Shannon's deficit rate at the count saddle. The same marked Fourier proof gives the exact-centered conditional bulk variance 4, and the predetermined clock still adds \(4Z\), since \(t_\star\sim j/s_\star\). The quadratic test changes by \(o(1)\) on the quoted grid even at those heights: its Lipschitz loss is polynomial in \(\sqrt n\) and the inverse mean deficit, while the grid is of order \((\log P)^{-30}\).

In this larger range the extreme upper process has a new deterministic shift. Suppose additionally \(\log j/\ell\to b\) with \(0\le b\le1-\epsilon\). Given a central count \(n=j+t\), write \(s_t=\beta(\rho_t)/\rho_t\), and use deficit units \(s_t V_i\). The processes
\[
 \sum_{i=1}^n\delta_{\,s_tV_i-\log n},
              \qquad
 \sum_{i=1}^n\delta_{\,n s_t V_i}
\]
converge to independent Poisson processes of intensities \((1+b)e^{-u}\,du\) on the upper edge and \(du\) on the lower edge. They are independent also of the Gaussian count and the projected Gaussian bulk. In particular the usual upper Gumbel recentering requires an additional \(\log(1+b)\); it is absent in every polynomial log-log window.

Indeed in \(s_t V\) units the visible saddle density is proportional to \(e^{-u}/(1-u/s_t)\) on \([0,s_t/2]\), with normalizer tending to 1. At \(u=\log n+z\) the denominator tends to \(1-b/(1+b)=1/(1+b)\); these cells stay a diverging distance below the truncation, since \(b<1\). At \(u=O(1/n)\) it tends to 1. Thus the individual cell probabilities are the asserted intensities divided by \(n\) plus \(o(1/n)\). Conditioning on the sum changes any fixed mixed factorial moment of these cells by \(1+o(1)\): pinning finitely many visible coordinates shifts the center for the other variables by \(O(\log n)=o(\sqrt n)\) in rescaled units, so the uniform density local CLT ratio is 1. The same argument with the marked bulk characteristic function works since the removed summands affect the scaled bulk by \(O((\log n)^2/\sqrt n)=o(1)\). Mixed disjoint cell factorial moments give independent Poisson limits; bounded upper cells can be extended to upper tails by the integrated saddle density bound. The estimates are uniform across bounded Gaussian count offsets and the arithmetic grid scale is smaller than \(1/(n s_t)\), giving the stated joint limit for prime configurations.
