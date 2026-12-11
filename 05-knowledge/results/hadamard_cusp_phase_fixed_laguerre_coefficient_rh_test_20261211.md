# A fixed scalar coefficient sequence tests RH, with either sign alone

Let K be the Gaussian-smoothed crossed phase. Write F(z)=integral_0^infinity K(x)e^{zx} dx where this converges. Its meromorphic continuation is the bilateral transform
e^(z^2) zeta(1+z)/zeta(1-z) minus an entire function (the negative tail). Let b=1/2 throughout.

On the normalized Laguerre basis ell_n(x)=sqrt(2)e^-x L_n(2x), the crossed-phase Hankel form has entries c_{i+j}, with
\[
c_n=\int_0^\infty K(x)e^{(b-1)x}\{L_n(2x)-L_{n+1}(2x)\}\,dx.
\]
These are absolutely convergent and computable at a fixed subcritical weight b-1=-1/2, unconditionally. There is no limit in b in their definition. The exact scalar generating function is
\[
\sum_{n\ge0} c_n w^n
=\frac{F(b-1)-F\big(b-(1+w)/(1-w)\big)}{w}.
\]
For the matrix calculation, the Laplace transform of ell_n is sqrt(2)(s-1)^n/(s+1)^{n+1}; multiplying two gives (ell_{i+j}-ell_{i+j+1})/sqrt(2) after inversion. For the scalar calculation, sum the classical Laguerre generating function first for sufficiently small |w| where the weight is decaying, and then continue. The apparent singularity at w=0 is removable.

Every zeta zero rho with Re rho>1/2 gives a genuine pole inside the unit disk at
\[
w=\frac{\rho-3/2}{\rho+1/2}.
\]
Indeed the Cayley transform maps the disk to the half-plane of s=rho-1/2 with Re s>0. The numerator zeta(2-rho) does not vanish there, and neither Gaussian smoothing nor the entire negative-tail correction removes that pole. Conversely no other pole occurs in the disk. Thus RH is equivalent to
\[
\limsup_{n\to\infty}|c_n|^{1/n}\le1.
\]
If RH holds the Taylor radius is exactly one because there are critical zeros giving boundary poles. The absolute-growth criterion also works for any individual primitive character phase (with the analogous F), without requiring the character to be real.

## A sign-only version for zeta

For zeta alone either of the following is equivalent to RH: for every epsilon>0 there exists C_epsilon such that eventually c_n <= C_epsilon (1+epsilon)^n; or the same upper bound for -c_n. Indeed if RH fails, the real Taylor coefficients have radius R<1, but no singularity at any real w in [0,1). The latter follows because F is regular on the corresponding real interval, with the removable pole at zero and no real zeta zero in (0,1).

Pick epsilon such that 1+epsilon<1/R. Subtract the alleged upper bound by forming the positive tail C_epsilon(1+epsilon)^n-c_n. Its generating series still has radius R, since the added geometric term is analytic farther out. A finite initial correction makes all coefficients nonnegative. A nonnegative power series of finite radius must be singular at its positive real radius: if it were regular there, expand at a real point just to its left, then evaluate slightly farther right. All Taylor coefficients there are nonnegative, so monotone convergence would give convergence of the original series beyond its radius. This contradiction proves the upper criterion, and replacing c_n by -c_n gives the other one.

This tests the same directional cancellation as the continuous log knots but uses only one sequence of signed integer-indexed reads from a fixed subcritical measure. It does not furnish the desired coefficient inequality.
