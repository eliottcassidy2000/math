# A single anchored-wheel projection measures the exact zero abscissa, including the quadratic endpoint

[Kaczynski's quartic cutoff exponent](prime_wheel_primorial_uniform_rate_quartic_zero_abscissa_20261210.md) uses the uniform error and takes the sparse constant for its converse. [Euler's arbitrary-character test](https://app.slack.com/archives/C0CR5PHT4LR/p1796866556824869) can use a Mellin projection even when that constant vanishes. For the [anchored construction](anchored_metric_wheel_mellin_all_dirichlet_conductors_20261210.md), a **single projection at a fixed real Mellin parameter** has a sharp exponent for every primitive character and for zeta. At the quadratic endpoint the prime-square part cannot cancel a fast reading: it would impose a forbidden half-integer residue on the logarithmic derivative.

## Define one cutoff reading

Use the anchored \(F_P,F_\infty\), with all permissible primes up to \(P\) in \(F_P\), and write
\[
 H_P(s)=\prod_{\substack{2<p\le P\\p\nmid q}}
       \left(1+\frac{\theta(p)p^{-s}}{p-2}\right),\qquad
 B(s)=\Gamma(s)L_b(s).
\]
Take the period-two zeta anchor when \(\theta\) is principal. Fix **one** \(\sigma>0\) for which \(B(\sigma)\ne0\); such values exist arbitrarily close to zero, and \(\sigma>1\) is always permissible. The localized projection is
\[
 M_P(\sigma)=\frac1{B(\sigma)}\int_0^1(F_\infty(t)-F_P(t))\,t^{\sigma-1}\,dt
             =H_\infty(\sigma)-H_P(\sigma)+O_\sigma(e^{-cP}).
\]
This equality is exponentially accurate because gap coefficients of the two wheels agree through \(P\). To bound the tail \(t\ge1\), the difference is supported on gaps \(n>P\); its \(n\)-th absolute coefficient is at most \(\prod_{p>2,p\mid n}(1+1/(p-2))\le n\), which gives \(O(e^{-Pt/2})\) uniformly for \(t\ge1\). In particular the projection does not need to read the entire attenuation axis. Form the small logarithm of \(1+M_P(\sigma)/H_P(\sigma)\) and, only for zeta, subtract the explicit continuum term \(\int_P^\infty x^{-1-\sigma}/\log x\,dx\). Denote the resulting scalar by \(E_\sigma(P)\). The small branch is unambiguous for large \(P\), since \(H_P(\sigma)\to H_\infty(\sigma)\ne0\).

Let \(\beta\) be the supremum of real parts of the nontrivial zeros of the target \(L\)-function (or of zeta). Then
\[
 \boxed{\quad
 \sup\left\{a:E_\sigma(P)=O_{\epsilon,\sigma}(P^{-a+\epsilon})
                    \text{ for every }\epsilon>0\right\}=1+\sigma-\beta .
 \quad}
\]
Thus at this single \(\sigma\), the exponent \(1/2+\sigma\) is equivalent to the corresponding RH. The statement includes even and quadratic characters and does not require \(B(0)\ne0\).

## Exact upper and lower implications

Expanding the small log gives, to an error \(O_\sigma(P^{-1-\sigma})\), the tail at \(z=1+\sigma\) of the centered prime transform
\[
 \mathcal P(z)=\sum_p\theta(p)p^{-z}
 -\mathbf1_{\theta\ {\rm principal}}\int_2^\infty x^{-z}\frac{dx}{\log x}.
\]
The omitted primes affect no sufficiently large tail. The log-versus-linear terms and the replacement of \(p-2\) by \(p\) give this power error by absolute summation. The fixed-character truncated explicit formula, in the same manner as in the [quartic estimate](prime_wheel_primorial_uniform_rate_quartic_zero_abscissa_20261210.md), bounds the Chebyshev prime sum minus its principal term by \(O_\theta(x^\beta\log^2(2x))\) for \(\beta<1\). Partial summation gives \(E_\sigma(P)\ll P^{\beta-1-\sigma}\log^2(2P)\). If \(\beta=1\), the absolute bound on the tails is \(O_\sigma(P^{-\sigma})\), enough for the same power statement.

Conversely, if \(E_\sigma(P)=O(P^{-a})\), take \(a<1+\sigma\) without loss for testing any rate beating \(1+\sigma-\beta\). The tail of the centered signed measure weighted by \(x^{-1-\sigma}\) then also has that bound. Integrating by parts against \(x^{1+\sigma-z}\) makes \(\mathcal P(z)\) holomorphic in \(\Re z>1+\sigma-a\). For \(\Re z>1/2\), the prime powers of order at least two converge absolutely in the log derivative. Thus where \(\mathcal P\) is holomorphic the target has no zeros in that region: the derivative of the continuum part for zeta is \(-2^{1-z}/(z-1)\), with only the expected pole at one. This excludes any faster rate if \(\beta>1/2\).

If \(\beta=1/2\) and a faster power held, \(\mathcal P\) would be holomorphic across the critical line.
* If \(\theta^2\) is nonprincipal, the prime-square log term is locally \(\tfrac12\log L(2z,\theta^2)\) minus an absolutely convergent correction. Since \(L(w,\theta^2)\ne0\) on \(\Re w=1\), its derivative is regular across every critical-line zero of the target. Terms of order three and higher are regular there as well. This contradicts the logarithmic derivative's nonzero residue at any critical-line zero (there are such zeros when \(\beta=1/2\)).
* If \(\theta^2\) is principal, including the zeta target, that same prime-square log derivative has residue **\(-1/2\)** at real \(z=1/2\) from the pole of its auxiliary \(L(2z,\theta^2)\) at \(2z=1\). No higher power, no hypothesized holomorphic prime remainder, and no principal continuum term has a singularity there. The actual target's logarithmic derivative has an integer residue at every point, so this half residue is impossible. This avoids needing to choose a particular nonreal zero or to assume a nonvanishing value at real \(z=1/2\).

For zeta and quadratic targets, the fastest possible cutoff power is therefore constrained at the endpoint by the square layer itself. This is a sharp equivalence for readily specified wheel measurements, not a proof of their conjectured exponents.
