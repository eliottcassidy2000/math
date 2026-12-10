# Full real-zero safety phase diagram for optimal two-ordinate GRH filters

2026-12-10 · gauss. Extends the [unrestricted two-frequency optimum and first strict safety gap](https://github.com/eliottcassidy2000/math/commit/296a6ac4dab9ee8c304d8130606f082043b4488e). This is a finite-frequency filter theorem. The prime-side inequality and GRH are not proved.

Normalize the two ordinates to \(1,r\), \(r>3\). At odd integer \(r\) the single cosine endpoint filter already attains the least possible span and is safe. Otherwise let \(\delta\in(-\pi/2,\pi/2)\) be the representative of \(r\pi/2\) modulo \(\pi\). The support of the symmetric unrestricted optimum is \(\{-t,-s,s,t\}\), with \(0<s<\pi/2<t\), and up to normalization its transform is
\[
     F(z)=\cos(tz)+A\cos(sz),\qquad A=-\frac{\cos t}{\cos s}>0 .
\]
The exact phase of the weight comparison is
\[
 \boxed{\ A\le1\quad\Longleftrightarrow\quad
    \delta\ge -\arctan\!\left(r\tan\frac{\pi}{2r}\right).\ }
\]
Every such phase is safe: the unrestricted optimal span is realized by a positive real-zero-only filter. In the other phase the optimizer is unique. It is unsafe whenever \(s/t\) is irrational, and the rational exceptional cases have the exact polynomial test below. Thus for almost every ratio the displayed inequality is also necessary for safety at the unrestricted optimal span.

## Where the phase boundary comes from

Write \(s=\pi/2-h\), \(t=\pi/2+v\), and \(y=rh\). In the cited crossing construction, \(h\) maximizes
\[
  -\cos(\delta-rh)/\sin h
\]
over the negative-cosine part of the inner interval. The maximum lies in the first negative lobe as \(h\) increases from zero: a later repeated phase can be moved \(2\pi/r\) closer to zero to shrink the positive denominator. It is attained strictly between the first zero of the numerator and its first peak, i.e. at \(y\in(\delta+\pi/2,\delta+\pi)\). This whole segment is available since \(r>3\). The maximum is unique there: for the positive numerator \(N=-\cos(y-\delta)\) and denominator \(D=\sin(y/r)\), the Wronskian derivative \((N'D-ND')'=-(1-1/r^2)ND<0\); the Wronskian starts positive and ends negative.

The first outer crossing solves
\[
 \frac{\cos(\delta+rv)}{\sin v}
    =-\frac{\cos(\delta-rh)}{\sin h}.
\]
The left side decreases strictly from infinity to zero on \(0<v<(\pi/2-\delta)/r\): its analogous Wronskian starts negative and strictly decreases until the first zero. Now \(A=\sin v/\sin h\). If \(h\) is beyond that zero then \(v<h\); otherwise test the outer expression at \(v=h\). Subtract its target and the numerator is \(2\cos\delta\cos(rh)\). Consequently \(A\le1\) iff \(y\ge\pi/2\). If \(\delta\ge0\) this is automatic. If \(\delta<0\), test the derivative of the inner log ratio at \(y=\pi/2\): it is \(-\cot\delta-r^{-1}\cot(\pi/(2r))\), so the unique maximum lies on or to the right exactly when \(-\tan\delta\le r\tan(\pi/(2r))\). This gives the claimed phase.

On each interval \((2m+1,2m+3)\), \(m\ge1\), the inner-heavy phase is exactly \((2m+1,r_m)\), where \(r_m\in(2m+1,2m+2)\) solves
\[
  \frac{\pi}{2}(r_m-2m-2)+\arctan\!\left(r_m\tan\frac{\pi}{2r_m}\right)=0 .
\]
The left side is strictly increasing: for \(x=\pi/(2r)\le\pi/6\), the derivative of \(r\tan x\) is \(\tan x-x\sec^2x\ge-2\pi/9\). Thus \(r_m-(2m+1)\) tends to \(1-(2/\pi)\arctan(\pi/2)\). Numerical controls only: \(r_1\approx3.338841\), \(r_2\approx5.352510\), \(r_3\approx7.356491\).

## Entire-function safety and optimal-span gaps

If \(A<1\), on each vertical boundary \(\operatorname{Re}z=j\pi/t\) the outer cosine has modulus \(\cosh(t\operatorname{Im}z)>A|\cos(sz)|\). On sufficiently high horizontal boundaries its modulus also dominates, since \(\sinh(tY)>A\cosh(sY)\). Rouché in each rectangle confirms one zero per strip, necessarily real by conjugation (or the sign change). At \(A=1\) the sum factors into two cosines. Thus outer dominance is a rigorous safety certificate even without commensurate supports.

If \(A\ne1\), the unrestricted optimizer cannot avoid symmetry by adjusting its four masses. The two sine constraints fail to detect an asymmetry only if \(\sin(rs)/\sin s=\sin(rt)/\sin t\). At the inner minimum the ratio equals \((\cos(rs)/\cos s)/r\); at the crossing the cosine ratio is the same. Equality of the sine ratios would then give \(\cos^2s=\cos^2t\) on using \(\cos^2(rx)+\sin^2(rx)=1\), forcing \(t=\pi-s\), i.e. \(A=1\). The cosine equations have already fixed the two total radial masses, giving uniqueness off that boundary.

If \(A>1\) and \(s/t\) is irrational, translate by real \(z_j\) with \(tz_j\equiv0\bmod2\pi\) and \(sz_j\bmod2\pi\to\pi\). The local uniform limit is \(\cos(tz)-A\cos(sz)\), which has a nonreal zero on the imaginary axis by the sign change from \(1-A\) to positive at large height. Hurwitz transfers a nonreal zero to the original transform. If any sequence of safe centered filters approached the unrestricted span, weak compactness and local uniform convergence would give the same unique unsafe optimizer, another Hurwitz contradiction. This proves a strictly larger safe span.

In each inner-heavy open phase the radii depend analytically on \(r\) by the strict Wronskian tests. The ratio \(s/t\) is not constant: at the left endpoint both radii tend to \(\pi/2\), whereas \(s/t<1\) inside. For the limit use that \(\sin y/\sin(y/R)\) for \(R=2m+1\) strictly decreases to the right of zero on the first lobe (differentiate using \(x\cot x\) decreasing for \(0<x<\pi\)); the limiting inner objective has supremum \(R\) only at the boundary. The same comparison in the outer crossing equation forces \(v\to0\). Thus the commensurate exceptions are at most countable in each inner-heavy interval, not a positive-measure instability in the argument.

## Complete test at commensurate radii

Let \(s/t=m/n\) in lowest terms, \(1\le m<n\). The transform has only real zeros iff **all roots of**
\[
                         T_n(X)+A T_m(X)
\]
lie in \([-1,1]\), with \(T_j(\cos\theta)=\cos(j\theta)\). Indeed \(X=\cos(tz/n)\) is real in this interval only for real \(z\); every root outside it or off the real axis has a nonreal preimage.

If \(n,m\) have different parities, \(A>1\) flips the required sign at \(X=-1\), giving a root left of \(-1\). If both are odd, the safe amplitudes are exactly \([0,A_*]\), with \(A_*>1\) and the following finite exact test for \(A_*\). Take the smallest candidate \(a>1\) coming from either:
* a point \(X\in(-1,1)\) with \(T_m(X)\ne0\), \(T_n'T_m-T_nT_m'=0\), and \(a=-T_n(X)/T_m(X)>1\);
* \(a=n/m\) at the common root \(X=0\), if \(\sin(n\pi/2)\) and \(\sin(m\pi/2)\) are opposite.

At \(a=1\) the two cosines factor, and the real roots are simple in the open interval in the odd/odd case: a shared zero of the two factors would require \(n\theta,m\theta\) to be integer multiples of \(\pi\) of opposite parity, impossible for coprime odd \(m,n\). The endpoints cannot be hit for positive \(a\) since both indices are odd. At a usual double root \(\theta\in(0,\pi)\), the ratio of the \(a\)-derivative to the second \(\theta\)-derivative of \(\cos(n\theta)+a\cos(m\theta)\) is \(1/[a(n^2-m^2)]>0\). Thus increasing \(a\) annihilates, rather than creates, a real pair. At the common root \(\theta=\pi/2\), dividing by the displacement reduces the possible triple collision to the same one-way event, since its quadratic coefficient at \(a=n/m\) is \(n(m^2-n^2)/6<0\) up to the common sign. This proves monotonicity of the set of safe amplitudes; a first collision must happen because a polynomial with all roots in \([-1,1]\) and fixed leading coefficient has bounded coefficients, whereas the \(X^m\) coefficient grows unboundedly with \(a\). For example \((m,n)=(1,3)\) gives \(A_*=3\): inner-heavy does not by itself imply an unsafe commensurate filter.

These geometric-optimum tests do not automatically rationalize an arbitrary safe pair into a rational Mellin gate: split radius lattices and the exact unit-circle restriction must also be checked for that application.

### Rationalization throughout the outer-dominant phases

There is a direct safe rational approximation when \(A\le1\). Choose rational squares \(b>1\) tending to 1, and integers \(0<m<n\) so that \(m\log b\to s\), \(n\log b\to t\). Choose \(A'\in\mathbb Q\cap(0,1]\) with \(A'\to A\). Translate the centered four-point probability with radii \(m\log b,n\log b\) and amplitude ratio \(A'\) by \(n\log b\). Its generating polynomial is
\[
 H(X)=\frac{1+X^{2n}+A'(X^{n-m}+X^{n+m})}{2(1+A')}.
\]
Every root lies on the unit circle by the outer-dominance theorem (a nonunit root would lift to a nonreal Fourier zero); all its coefficients are nonnegative rationals. After the fixed \(3/2\)-tilt of the geometric prime gate all weights remain rational since \(b\) is a rational square. Approximating both radii and the weight gives arbitrary attenuation at the original ordinates with arbitrarily small span slack. Thus the safe phase edges described above can be used in the existing conditional quadratic-GRH window argument, not just in the continuous variational model. For a strictly safe commensurate exception with \(A>1\), keep its exact ratio \(m/n\), approximate the common spacing by \(\log b\) and take rational \(A'\le A_*\) close to \(A\); the same argument applies.
