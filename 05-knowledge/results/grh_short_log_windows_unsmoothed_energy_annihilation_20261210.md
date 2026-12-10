# GRH: short unmodulated energy windows cannot hide off-line zeros

The [frequency-marked dyadic test](https://github.com/eliottcassidy2000/math/commit/e0f67aa76aed83cb870c301f083b089c152ee48e) and [global Gaussian energy](https://github.com/eliottcassidy2000/math/commit/6d9d34a338d7e1db3bbb2c8cfdaf529fad7f7b98) detect off-line zeros through frequency separation. Here the actual test samples **only the unmodulated squared prime discrepancy**, on arbitrarily located short windows. The proof uses a Gaussian and an annihilating polynomial only as a witness to a lower bound, not as an arithmetic filter the test needs to know.

Fix a primitive Dirichlet character, including the zeta case, and the ramp
\[
 W(u)=(1-u/2)_+-2(1-u)_+,\qquad F(t)=e^{-t/2}\sum_n\Lambda(n)\chi(n)W(ne^{-t}).
\]
Let \(a_*=\sup_\rho(\Re\rho-1/2)\), where the supremum is over nontrivial zeros. For any window half-width \(L=L(T)\) with \(L=o(T)\) and \(L/\log T\to\infty\),
\[
 \lim_{T\to\infty}\frac1T\log\left(\int_{T-L}^{T+L}|F(t)|^2\,dt\right)=2a_* .
\]
No assumption that the supremum is attained is needed. The same exponential growth holds with primes only when \(a_*>0\). On GRH both streams are bounded, so on either stream a subexponential energy bound on **any unbounded subsequence** of such centers is equivalent to GRH for the given character. For example \(T=j\log2\), \(L=(\log(j+2))^{1+\epsilon}\) works, with no scheduled frequency. The underlying primes are at most \(2e^{T+L}\). This is not an arithmetic proof of the energy bound.

## Isolate one zero without needing a uniform zero gap

The integrated explicit formula in the earlier ramp note gives
\[
 F(t)=\sum_\lambda A_\lambda e^{\lambda t}
      +O_\chi((1+t)e^{-t/2}),\quad t\ge0,
 \qquad \lambda=\rho-1/2,\quad
 A_\lambda=-m_\rho\,\frac{2^\rho-2}{\rho(\rho+1)} .
\]
The residues are absolutely summable, with a nonzero coefficient at every distinct zero, and the functional equation gives \(a_*\ge0\). This already gives the upper bound. For the lower bound shrink the window if necessary to \(\ell=\min(L,T^{1/4})\), and fix one zero \(\lambda_0=a_0+i\gamma_0\) with \(a_0\ge0\) as near \(a_*\) as desired. Set \(\sigma=\ell/(10\sqrt T)\) and \(R=10\sqrt T/\sigma\). Form
\[
 P(z)=\prod_{\substack{\lambda\ne\lambda_0\\|\Im\lambda-\gamma_0|\le R}}
                  \frac{z-\lambda}{\lambda_0-\lambda},
 \qquad
 \phi(v)=P(-\partial_v)\bigl[g_\sigma(v)e^{-i\gamma_0v}\bigr],
\]
using each location once. The polynomial degree \(N\ll R\log(2+R)=o(T)\) by standard fixed-character zero counting. Integration by parts gives the exact test value on a mode:
\[
 \int_{\mathbb R}\phi(v)e^{\lambda(T+v)}\,dv
 =e^{\lambda T}P(\lambda)\exp\bigl(\sigma^2(\lambda-i\gamma_0)^2/2\bigr).
\]
Thus all the competing frequencies in the finite band are removed exactly. The chosen zero contributes \(A_{\lambda_0}e^{\lambda_0T+\sigma^2 a_0^2/2}\).

## Control the price of the annihilator

One needs more than the crude \(N\log R\) cost; it would impose an unnecessary extra logarithm on the window. Expand \(P(z)=\prod_{\lambda\ne\lambda_0}(1+(z-\lambda_0)/(\lambda_0-\lambda))\) over the included band. Centered at this one fixed zero, there is a positive minimum distance to any other zero in a fixed bounded region. Outside that region, the number at distance \(\le r\) is \(O_{\chi,\lambda_0}(r\log(2+r))\) for \(r\ge1\). Dividing into dyadic distance shells gives
\[
 \sum_{\rm included}\log\bigl(1+C R/|\lambda-\lambda_0|\bigr)
 =O_{\chi,\lambda_0,C}(R\log(2+R))=o(T)
\]
for every fixed \(C\). Indeed the shell of radius \(2^{-j}R\ge1\) pays \(O((j+1)2^{-j}R\log(2+R))\); the finitely many distances below 1 cost \(O(\log R)\).

For \(k\le N\), differentiation of the Gaussian, or Cauchy's formula on circles of radius \(\sigma\sqrt{k}\) for \(k\ge1\), gives
\[
 |(-\partial_v-\lambda_0)^k[g_\sigma(v)e^{-i\gamma_0v}]|
 \le C \sigma^{-1}\bigl(C(1+\sqrt N/\sigma)\bigr)^k e^{-v^2/(4\sigma^2)} .
\]
The constants may depend on the fixed zero. Here \(\sqrt N/\sigma=O(R\sqrt{\log T/\ell})=O(R)\). Expanding the product and using the shell bound yields
\[
             |\phi(v)|\le e^{o(T)} e^{-v^2/(4\sigma^2)} .
\]
In particular its \(L^2\) norm is \(e^{o(T)}\) as an upper bound, and the integral outside \(|v|\le\ell\) is exponentially negligible even against \(e^{|T+v|/2}\).

For a mode outside the band, the same product estimate gives \(|P(\lambda)|\le e^{o(T)}(1+C|\Im\lambda-\gamma_0|/R)^N\). Its Gaussian damping \(\exp(-\sigma^2(\Im\lambda-\gamma_0)^2/2)\) dominates this uniformly: \(\sigma^2R^2=100T\), \(N=o(T)\), and \(\log(1+Cx)=O_C(x^2)\) for \(x\ge1\). Summing the absolutely summable coefficients, all exterior modes contribute \(O(e^{-cT})\) for some \(c>0\), even multiplied by their real growth \(e^{T/2+O(\sigma^2)}\). The prime formula error inside the window is also exponentially negligible; extend the literal prime stream by zero at negative times and use the same global Gaussian tail bound for the difference outside. If prime powers are discarded, their normalized contribution is only \(O_\chi(1)\) by Chebyshev, hence costs \(e^{o(T)}\) against this test. That is still negligible relative to the chosen residue whenever \(a_0>0\).

It follows that the integral of the actual stream against \(\phi\) **restricted to the observed window** has magnitude at least \(e^{a_0 T-o(T)}\), for the full stream even when \(a_0=0\). Cauchy–Schwarz with the subexponential \(L^2\) cost proves the energy lower exponent \(2a_0\); take the supremum over fixed zeros. Thus cancellations among inaccessible frequencies cannot create a quiet short window at any large center if there is a zero off the line. The actual energy inequality still concerns the signed prime stream rather than the already-controlled zero-side packets.
