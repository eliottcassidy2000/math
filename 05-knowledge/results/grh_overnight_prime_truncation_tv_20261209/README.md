# Overnight pass 1: why a fixed prime cutoff cannot certify the all-order GRH moment test

This extends the [one-sample Bernstein-row criterion](../grh_overnight_bernstein_and_nonabelian_prime_20261209/README.md)
and is complementary to the [dilation-norm obstruction](../grh_real_integer_pick_matrices_20261209/OPERATOR.md).
The previous result is an exact test for actual completed zeta functions.
Here we isolate a failure of a particular proof strategy, not of that
criterion and not an off-line zero for any zeta function.

Write \(s=1/2+w,\ z=w^2\) on the positive sqrt branch, and
\(Q(z)=(\Xi'_K/\Xi_K)(s)/(2w)\). Let \(A(w)\) be the archimedean
and log-discriminant terms in \(\Xi'_K/\Xi_K\) (excluding 1/s and
1/(s-1)). For \(\Re s>1\) let
\[
 S_K(w)=\sum_n \Lambda_K(n)n^{-1/2-w},\quad
 S_Y(w)=\sum_{n\le Y}\Lambda_K(n)n^{-1/2-w}.
\]
Thus \(2wQ=A+1/(w-1/2)+1/(w+1/2)-S_K\).

## 1. Exact signed density and the raw cutoff's spurious zero

If \(A_0\) is holomorphic on the closed right half-plane with at
most logarithmic growth there, and real on the real axis, then
\[
 {A_0(w)\over 2w}
  ={1\over\pi}\int_0^\infty {\Re A_0(iu)\over z+u^2}\,du .
\]
For real \(w>0\), apply the residue theorem to
\(A_0(v)/(v^2-w^2)\) on a right semicircle, sending its radius
to infinity. The arc is negligible; on the vertical segment
reality pairs the two ends. Holomorphic continuation proves the
formula off the negative slit. It applies to the gamma terms
of the completed zeta (the digammas have positive real input
on this half-plane, and logarithmic growth), finite Dirichlet
polynomials, and the regularized terms below. In particular a
single prime-power term with exponent \(\ell=\log n\) contributes
a cosine density. There is no norm discount of \(n^{-1/2}\):
the weighted variation of the term at a fixed sampling a is
\(\Lambda_K(n)n^{-1/2}\pi^{-1}\int_0^\infty
|\cos(\ell u)|/(a+u^2)\,du\). The integral tends to \(1/\sqrt a\),
by uniform continuous approximation of the weight on compact
intervals, periodic averaging of absolute cosine, and tail control.
Thus summing absolute individual densities diverges.

Under raw truncation \(S_K\mapsto S_Y\) the archimedean and
prime-polynomial terms give a finite signed density
\(\Re(A-S_Y)(iu)\,du/[\pi(a+u^2)]\) pushed forward by
\(t=a/(a+u^2)\). But the rational part left in Q is
\[
 \frac{1}{z-1/4}.
\]
This inserts a false atom of weight \(1/(a-1/4)\) at
\(t_* =a/(a-1/4)>1\) in the real-sample moment packet.
Its Bernstein-row absolute sum is exactly
\[
 \frac1{a-1/4}\left(\frac{a+1/4}{a-1/4}\right)^N .
\]
The signed density contributes a uniformly bounded variation for
each fixed Y. By the reverse triangle inequality the displayed
exponential rate is the exact limsup (indeed limit of Nth roots)
of every finite raw cutoff. This is true even over Q, where RH
is the independently verified case. The finite Euler polynomial
has no pole to cancel the pole-removal factor of \(\Xi_K\).

## 2. Match the pole: the fixed-cutoff obstruction persists in TV

A natural repair is to replace the missing Euler tail by its
unit-residue main term \(Y^{1-s}/(s-1)\). This matches the pole
and converges to the true Euler reading on compact subsets of
\(\Re s>1\). Its new numerator in \(2wQ_Y\) is
\[
 A_Y(w)=A(w)-S_Y(w)+\frac1{w+1/2}
                 +\frac{1-Y^{1/2-w}}{w-1/2}.
\]
The last pole is removable. By Section 1 the moments of \(Q_Y\)
are represented by an **absolutely continuous** finite signed
measure \(\mu_Y\) on [0,1]: push forward
\(\Re A_Y(iu)\,du/[\pi(a+u^2)]\). The change of variable is
smooth and injective away from measure-zero endpoints.
Consequently the cutoff has subexponential variation automatically,
whether or not its signed density is nonnegative. Passing a growth
bound on this approximate function has no implications for GRH.

For any finite signed real measure \(\mu\) on [0,1], set
\(V_N(\mu)=\sum_{j=0}^N|\int \binom Nj t^j(1-t)^{N-j}\,d\mu|\).
Then
\[
                   \lim_{N\to\infty}V_N(\mu)=\|\mu\|_{\rm TV}.
\]
The upper bound is immediate by the partition of unity. For lower
bounds test the row against values \(f(j/N)\) for continuous
real \(|f|\le1\). Its sum tends to \(\int f\,d\mu\) by uniform
Bernstein approximation. Taking the supremum over continuous f
yields total variation by regularity of finite signed measures.

On RH for K the true measure \(\mu\) is positive **pure point**,
with mass \(m_0\), carried by the squared zero ordinates in the
preceding checkpoint. Thus for every fixed cutoff Y,
\[
       \lim_{N\to\infty}V_N(\mu-\mu_Y)
            =m_0+\|\mu_Y\|_{\rm TV}\ \ge m_0 .
\]
The error is already large in a field that really satisfies RH.
But, for each fixed N, convergence in the Euler region and Cauchy
differentiation give \(V_N(\mu-\mu_Y)\to0\) as Y tends to infinity.
This precisely locates the difference in orders of limits.
Nor can any other absolutely continuous correction yield
uniform-in-all-N convergence to the on-line moment data.

## 3. Size of an admissible resolution-dependent smoothing

There is a quantitative positive direction despite this no-go.
For the binomial row vector \(B_N(t)=(\binom Nj t^j(1-t)^{N-j})_j\),
differentiate and use Cauchy–Schwarz for the binomial variance:
\[
 \|B_N'(t)\|_1\le\sqrt{N/[t(1-t)]}.
\]
On putting \(t=a/(a+u^2)\) and integrating, this gives
\[
 \|B_N(t(u))-B_N(t(v))\|_1
  \le \min\{2,\ 2\sqrt N\,|\arctan(u/\sqrt a)-\arctan(v/\sqrt a)|\}.
\]
The endpoint follows by continuity. Consequently a coupling which
moves each positive unit of spectral mass by average angle
\(o(N^{-1/2})\) gives a vanishing row error on that diagonal.
This identifies a scale and norm in which a **positive** approximation
could work. It does not construct one from the prime data. The next
test is to ask whether a prime filter with the main term canceled and
resolution chosen jointly with N can guarantee this error or certify
nonnegativity without assuming a zero measure from the start.

The replay checks exact binomial evaluations of the spurious atom and a
uniform density versus atom control. All the truncation and angle
bounds above are proved independently of that finite control.
