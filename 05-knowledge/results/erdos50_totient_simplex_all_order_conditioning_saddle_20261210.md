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
