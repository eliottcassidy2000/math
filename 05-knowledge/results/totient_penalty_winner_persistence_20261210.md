# Persistence and switches under stronger totient prefix penalties

2026-12-10 · gauss. **Proved for the marked Poisson limit.** This extends the [raw-rank law for the best totient certificate](https://github.com/eliottcassidy2000/math/commit/cb543fcdc055cc665a05e7f0d0ae04c8b40c5124). Let the score of a raw prime-gap point be \(Y/U^\theta\), where \(U=1+D\) is its prefix price and \(\theta\ge0\). In the published limiting model, after dropping the immaterial arrival coordinate, the points have intensity \(dY/Y^2\,\nu(dU)\), where \(D\) has the Dickman distribution and \(\nu\) is the law of \(U\). Write \(I(\theta)\) for the winning point.

For every fixed \(r>1\),
\[
\lim_{\theta\to\infty}\Pr\bigl(I(\theta)=I(r\theta)\bigr)=\frac{\log r}{r-1}.
\]
Thus doubling a very large penalty keeps the winning certificate with probability \(\log 2\); a factor five keeps it with probability \(\log(5)/4\). These endpoint agreements are also probabilities of **no switch anywhere** across the corresponding interval. The expected number of switches from penalty 0 through \(T\) is \(\frac12\log T+C+o(1)\) for a finite constant \(C\).

These are limiting certificate laws, not optimal actual totient ball laws. The large-penalty limit follows the marked-model limit. This does not give a joint growing-penalty theorem for the original first \(N\) gaps.

## Winner marks and the no-switch probability

Put \(W=\log U\), let \(\mu\) be its law, and let \(c_a=\int e^{-aw}\mu(dw)\). At penalty \(a\), the intensity in score \(z=Y e^{-aW}\) is \(z^{-2}dz\,e^{-aw}\mu(dw)\). The winner mark has tilted law \(P_a(dw)=e^{-aw}\mu(dw)/c_a\), independent of the top score \(Z\), and \(1/Z\) is exponential of rate \(c_a\).

At penalty \(b>a\), a competitor with mark \(v<w\) beats this winner if its old score lies between \(Z e^{-(b-a)(w-v)}\) and \(Z\). No competitor with \(v\ge w\) can beat it. The Poisson count in this region has conditional mean
\[
c_aZ^{-1}\int_{v<w}\left(e^{(b-a)(w-v)}-1\right)dP_a(v).
\]
Integrating the exponential \(1/Z\) gives
\[
\Pr(I(a)=I(b))=\int
\frac{dP_a(w)}{1+\int_{v<w}(e^{(b-a)(w-v)}-1)dP_a(v)}.
\]
This is a one-dimensional instance of [extremal concurrence](https://arxiv.org/abs/1503.05748). The scores on the log scale are lines \(\log Y-\theta W\). If one line is highest at both endpoints, it is highest between them too. On a compact parameter interval \([a,b]\) only finitely many points can ever win: their score at \(a\) is at least the positive maximum score at \(b\).

The Dickman density is \(c\rho(t)\) for \(t\ge0\), where \(c=e^{-\gamma}\), \(\rho(t)=1\) on \([0,1]\), and \(0\le\rho\le1\). Hence \(\mu\) has density \(c e^w\rho(e^w-1)\), which is \(c e^w\) on \(0<w<\log2\). Under \(P_a\), \(aW\) converges to a rate-one exponential, in density on each compact set and with uniformly small tails. With \(b=ra\), rescale both arguments in the displayed probability. On a compact set the denominator converges uniformly, since its inner exponential ranges over a bounded interval and the rescaled densities converge uniformly. Outside the compact set the integrand is bounded by one. The limit is therefore
\[
\int_0^\infty \frac{e^{-x}\,dx}{1+\int_0^x(e^{(r-1)(x-y)}-1)e^{-y}dy}
=\int_0^\infty\frac{r\,dx}{e^{rx}+r-1}
=\int_0^1\frac{dt}{1+(r-1)t}.
\]
This proves the claimed formula. The computation only needs a bounded density near zero with a positive limit there, and local convergence of that density; the remaining probability mass is exponentially suppressed by the tilt.

## Switch intensity

Two lines with marks \(w>v\) cross at penalty \(a\) and score \(z\) if their two raw values are \(z e^{aw},z e^{av}\). The Jacobian from \((z,a)\) to the two raw values is \(z(w-v)e^{a(w+v)}\). For this crossing to be a switch, no other point may have score greater than \(z\) at \(a\), an event of probability \(e^{-c_a/z}\). Triple ties have probability zero by continuity of the raw values. By the Poisson pair formula, the expected switch rate in \(a\) is
\[
\lambda(a)=
\int_{w>v}\!\int_0^\infty (w-v)e^{-a(w+v)}z^{-3}e^{-c_a/z}\,dz\,\mu(dw)\mu(dv)
=\tfrac12\mathbf E_{P_a\otimes P_a}|W-W'|.
\]
Finiteness near \(a=0\) follows from integrability of the Dickman mark. For large \(a\), the unnormalized tilted density is exactly \(c e^{-(a-1)w}\) up to \(\log2\), and bounded by this density past that point. Compared with a rate-\((a-1)\) exponential, the discrepancy is exponentially small in total variation and in first absolute moment. Since the mean absolute difference of two iid rate-\(s\) exponentials is \(1/s\), this gives \(\lambda(a)=1/[2(a-1)]+O(2^{-a})\) as \(a\to\infty\). Integration proves the expected-switch asymptotic, with \(C\) given by the convergent difference of the rate integral and \(\frac12\log T\).

### Exact rational replay of the limiting probability

```python
from fractions import Fraction as Q

for r in (2, 3, 5, 17):
    # The t-integrand decreases, so the two sums bracket it exactly.
    n = 100
    lo = sum(Q(1, n+(r-1)*j) for j in range(1,n+1))
    hi = sum(Q(1, n+(r-1)*j) for j in range(n))
    x = Q(r-1,r+1)
    # log(r) = 2 atanh((r-1)/(r+1)).
    s = 2*sum(x**(2*k+1)/ (2*k+1) for k in range(200))
    err = 2*x**401 / (401*(1-x*x))
    assert lo < s/(r-1) <= (s+err)/(r-1) < hi
```
