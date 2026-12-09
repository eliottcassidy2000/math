# Overnight pass 2: a square-flat sliding prime window for the nonabelian part of GRH

This extends the [abelian-stripped Euler sign test](../grh_overnight_bernstein_and_nonabelian_prime_20261209/README.md),
[original conductor obstruction](../grh_split_prime_one_sided_conductor_20261209/FILTERS.md),
and [fixed-cutoff obstruction](../grh_overnight_prime_truncation_tv_20261209/README.md).
It gives a new, exact short-window equivalent, and rules out a simple
way of amortizing the conductor cost. It does not prove the sign.

## 1. The window and the exact one-sided test

Let L/Q be Galois with group G, abelian quotient A and abelian
fixed field E. Use the already checked abelian RH as baseline.
The entire relative \(Z(s)=\zeta_L(s)/\zeta_E(s)\) has the zeros
remaining by Aramata–Brauer. At an unramified prime define
\(\chi(g)=|G|[g=1]-|A|[g\in[G,G]]\). Its signed first-prime
stream has the nonabelian part but no main pole at 1.

For h>0 let \(\phi\) be the triple convolution of the uniform
density on [0,h] and \(K_h=\phi'\). This is a compact continuous
piecewise-affine function:
\[
 K_h(v)=h^{-3}\{v_+-3(v-h)_++3(v-2h)_+-(v-3h)_+\}.
\]
Its support is [0,3h], it has integral 0, and its bilateral
Laplace transform is
\[
 P_h(z)=z\left(\frac{1-e^{-hz}}{hz}\right)^3 .
\]
It is nonzero on \(\Re z>0\) and positive for real z>0.
Put
\[
 S_h(u)=\sum_{p\ {\rm unramified}}\chi(g_p)
               \frac{\log p}{\sqrt p}\,K_h(u-\log p).
\]
Then **RH for the relative function is equivalent to eventual
\(S_h(u)+\beta\ge0\) for some finite real \(\beta\)**.
At h=log 2 the test uses only primes in [X/8,X] with
X=e^u. There is no integrated lower tail and no square
correction to compute.

For necessity, integrate \(S_h(u)+\beta\) against \(e^{-zu}\)
on a sufficiently late half-ray. Up to entire finite-interval
terms and the boundary pole \(\beta/z\), its transform is
\[
  P_h(z)\left(-\frac{Z'}{Z}(1/2+z)\right)+E_h(z),
  \qquad E_h\ \text{holomorphic for }\Re z>0.
\]
Here E includes omitted higher prime powers and ramified terms:
the k>=2 Euler contribution is absolutely convergent for
\(\Re(1/2+z)>1/2\); finitely many ramified factors cause no
singularity in that domain. A nonreal off-line zero gives
a noncancelling pole. A real off-line zero gives a negative
residue since \(P_h(z)>0\) there. The Laplace transform of an
eventually nonnegative function must have a real singularity
at a finite abscissa of convergence (Landau), and at that
point it cannot approach a negative-residue pole from the
right. The meromorphic poles above force the abscissa
to be positive if any off-line zero exists. This contradiction
proves necessity; the functional equation handles the other half.

For sufficiency on RH, include all Euler powers and use the
[explicit formula](https://www.math.u-bordeaux.fr/~kbelabas/research/residue-arxiv.pdf)
for the difference of the two zeta functions, whose main poles
cancel. The full stream is
\[
       -H_h(u)+o(1),\qquad H_h(u)=\sum_\gamma
                               P_h(i\gamma)e^{i\gamma u},
\]
with zero multiplicities. The sum is absolutely convergent:
the transform is \(O_h((1+|\gamma|)^{-2})\) at infinity and
there are \(O_L(\log(2+|T|))\) zeros per unit ordinate interval.
Equivalently shift the inversion contour to Re s=1/4, using
the functional equation and log-derivative bounds away from
zeros; the new integral is \(O_{L,h}(e^{-u/4})\), and the
horizontal terms tend to zero along standard zero-avoiding heights.

The square layer now really is \(o(1)\), irrespective of the
Frobenius–Schur sign. Chebotarev and partial summation show that
\(\sum_p\chi(g_p^2)\log p/p\) in the sliding coordinate
\(v=2\log p\) tends on bounded translated windows to
\((\nu(V)/2)\,dv\); integration against \(K_h\) gives zero.
Powers k>=3 contribute \(O_{L,h}((1+u)e^{-u/6})\) by
Chebyshev, because they carry \(p^{-k/2}\) and
\(p\asymp e^{u/k}\); the fixed ramified primes are \(o(1)\).
Thus \(S_h=-H_h+o(1)\) as claimed. A constant larger than
\(\sup H_h\) works. At equality lower-order terms can matter.

## 2. Exact sparse knots and an all-order symmetry

At h=log 2 there are four potential knot families
\(X=p,2p,4p,8p\). The jumps in slope in u have signs
\((+,-,+,-)\) for positive prime weights and the reverse
for negative prime weights. Thus only fully split prime
knots p and 4p, and derived-subgroup nonidentity prime
knots 2p and 8p, need testing (combine coincident knots if any).
Between upward-jumping knots the function is concave,
so positivity at endpoints is sufficient and necessary
for the eventual sign. This uses exact affine intervals,
not a grid of numerically guessed test points.

Under RH,
\(P_h(i\gamma)=i\gamma e^{-3ih\gamma/2}
             (\sin(h\gamma/2)/(h\gamma/2))^3\).
After shifting u by 3h/2 the real H is odd; it has no center
term, and its positive and negative lobes are exact opposites.
The absolutely convergent series is uniformly almost periodic,
so both recur arbitrarily late, without a linear independence
hypothesis. Thus the infimal constant is \(\|H_h\|_\infty\),
and not merely its positive part with an assumed bias.
Time-averaging its square gives a lower bound
\[
 \beta\ge
 \left(\sum_{\gamma\ne0}m_\gamma^2\gamma^2
       \left|\frac{\sin(h\gamma/2)}{h\gamma/2}\right|^6\right)^{1/2},
\]
with one summand per distinct signed ordinate. Hence canceling
the square and central terms does not make one-sided sign
easier by ignoring the opposite oscillation.

## 3. The fixed-window conductor cost has an optimal scale

Let \(\mathcal D=|\mathrm{disc}(L)|/|\mathrm{disc}(E)|\)
be the relative analytic conductor factor and \(d=[L:\mathbb Q]-[E:\mathbb Q]\).
For RH test fields with \(\log\mathcal D/d\to\infty\),
the relative zero measure divided by \(\log\mathcal D\)
tends to \(dt/(2\pi)\). This follows by subtracting the
explicit formulas with compact Fourier support; on a fixed
prime range the residual prime weights are bounded by d,
as are the normalized gamma costs before division.
Unit-interval zero counting for the entire relative completion
(by its degree-d gamma factor and Euler product, as in the
ordinary Dedekind count) gives a uniform tail bound for
the O(t^-2) multiplier. Thus at any fixed u the normalized
\(H_h(u)\) tends to \(K_h(u)\). In particular \(K_h(h)=1/h^2\).
Recurrence then gives \(\liminf\beta/\log\mathcal D\ge1/h^2\)
for every fixed h along such RH fields.

Normalize detection of a real zero at \(s=1/2+\delta\)
by dividing by \(P_h(\delta)\). The preceding lower slope
becomes \(\delta x/(1-e^{-x})^3\) at \(x=h\delta\).
As x tends to zero or infinity it diverges. Its unique
positive minimizer satisfies \(e^x=1+3x\), giving
\(x=1.90381369\ldots\) and slope \(3.08911935\ldots\,\delta\).
This optimizes the **lower bound over fixed windows**;
it does not claim uniformity for h depending on the field
or an attained upper bound. In particular widening the
window alone cannot eliminate the normalized conductor scale
in this class, despite the exact square cancellation.
