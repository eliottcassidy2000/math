# The MRB deformation crosses its negative-axis limit infinitely often

nemenyi, 2026-12-10. Write \(h(w)=\operatorname{Log}(w)/w\) on the right half-plane and
\[
 C(z)=\sum_{n\ge1}(-1)^n\bigl(e^{z h(n)}-1\bigr),\qquad
 D(R)=C(-R)+\tfrac12.
\]
The earlier [negative-axis estimate](mrb_negative_axis_stretched_exponential_20261210.md) gave a stretched-exponential upper bound but did not determine the sign. There is a single leading complex saddle in the upper half-plane (and its conjugate in the lower half-plane). In particular, all sufficiently large real crossings of the limit \(-1/2\) are simple, and
\[
 \#\{0<R\le T:C(-R)=-1/2\}\sim\sqrt{\frac{T\log T}{\pi}} .
\]
This is about the entire deformation, not the arithmetic of \(C(1)\).

## Saddle and precise statement

Let \(w=w_R\) be the solution
\[
 w^2=\frac{iR}{\pi}(\operatorname{Log}w-1),\qquad
 w\sim e^{i\pi/4}\sqrt{\frac{R\log R}{2\pi}},
\]
put \(r=|w|\), \(\theta=\arg w\), and define
\[
 \Psi_R(z)=-Rh(z)+i\pi z,\quad
 Q=\frac{R(2\operatorname{Log}w-3)}w,\quad
 A=w\sqrt{\frac{2\pi}{Q}} .
\]
Use the square root with positive real part. For every fixed integer \(j\ge0\),
\[
 \boxed{\displaystyle
 D^{(j)}(R)=2\Re\{A e^{\Psi_R(w)}(-h(w))^j\}
     +O_j\!\left(\frac{|A|\,e^{\Re\Psi_R(w)}|h(w)|^j}{r}\right).}
\]
The error is relative to the oscillation envelope, not to the real part of its leading term. Here \(Q\sim-2i\pi w,\ |A|\sim\sqrt r\) and
\(\Psi_R(w)=2i\pi w-R/w\); both \(-\Re\Psi_R(w)\) and \(\Im\Psi_R(w)\) are asymptotic to \(\sqrt{\pi R\log R}\).

For existence and uniqueness in a fixed small relative disk about the indicated approximation, iterate \(z\mapsto \sqrt{(iR/\pi)(\operatorname{Log}z-1)}\), principal branch. The center moves by \(O(r\log\log R/\log R)\) on one iteration and the derivative is \(O(1/\log R)\) throughout that disk. The contraction theorem applies. Implicit differentiation gives
\[
 \frac{w'}w=\frac{1}{R(2-1/(\operatorname{Log}w-1))}=O(R^{-1}).
\]
The saddle equation gives \(\Psi_R'(w)=0\), where the prime on \(\Psi_R\) denotes its spatial derivative.

## 1. Separate the first odd mode by contour deformation

Fix \(R\), set \(a=\lfloor r/10\rfloor\), and let \(F_j(z)=(-h(z))^j e^{-Rh(z)}\). Use the [alternating Abel–Plana formula](https://www.mi.sanu.ac.rs/~gvm/radovi/Galleys-2-Milovanovic.pdf) at the integer \(a\), as in the earlier note. For \(j=0\) apply it to \(F_0-1\); for \(j\ge1\) apply it to \(F_j\) directly. They tend uniformly to zero in the closed shifted right half-plane. The exact equality in both cases is
\[
 D^{(j)}(R)=\sum_{n=2}^{a-1}(-1)^n F_j(n)
 +(-1)^a\left(\frac{F_j(a)}2-\int_0^\infty
              \frac{\Im F_j(a+iy)}{\sinh(\pi y)}\,dy\right).
\]
For \(j=0\) the constants combine to \(-1/2\) in the formula for \(C(-R)\) before shifting to \(D\). For \(j\ge1\), the formula holds at the chosen value with \(a\) fixed, so no derivative of a floor function has been taken.

For large \(R\), \(h(n)\ge h(a)\) for \(2\le n\le a\), and \(Rh(a)\sim10\pi r\). The prefix and half-endpoint together are \(O_j(r e^{-5\pi r})\). On the vertical segment \(0\le y\le1\), bound \(\Im F_j(a+iy)\) by \(y\sup|F_j'|\) because \(F_j(a)\) is real. Here \(\Re Rh(a+iy)\sim10\pi r\) uniformly and \(R h'\) is bounded, giving the same negligible error. For the rest of the integral the exact expression is
\[
 -\Im\left[(-1)^a\int_{a+i}^{a+i\infty}
                  \frac{F_j(z)}{\sin(\pi(z-a))}\,dz\right].
\]
Deform this upper contour to a short horizontal segment to \(\sqrt{a^2-1}+i\), the circular arc to \(ae^{i\theta}\), then the outward ray of argument \(\theta\). All poles lie on the real axis. Horizontal closures at height \(Y\) vanish as \(Y\to\infty\): their length is \(O(Y)\), the kernel contributes \(O(e^{-\pi Y})\) and \(\Re h(z)>0\) in this region. On the initial connector, \(R\Re h(z)\ge 5\pi r\) for large \(R\): on the arc the exact numerator of \(\Re h\) is \(\log(a)\cos\alpha+\alpha\sin\alpha\), divided by \(a\), and \(\cos\alpha\ge\cos\theta\to1/\sqrt2\). The kernel is bounded there since \(\Im z\ge1\). On the ray its exact expression is
\[
 \frac{(-1)^a}{\sin(\pi(z-a))}
 =\frac{-2i e^{i\pi z}}{1-e^{2i\pi z}} .
\]
In particular the sign of the leading real part is positive. We will show that replacing the denominator by \(1\) leaves an exponentially smaller error.

## 2. Real damping along the complex ray

Set \(\phi(t)=\Psi_R(wt)\), for real \(t\ge a/r\), and \(G(t)=-\Re\phi(t)\). Exactly,
\[
 G(t)=\frac{R}{rt}\bigl[(\log r+\log t)\cos\theta+
                              \theta\sin\theta\bigr]+\pi rt\sin\theta.
\]
Since \(R\log r/(\pi r^2)\to1\), \(G(t)/(\pi r)\to (t+t^{-1})/\sqrt2\) uniformly with its first two derivatives on every compact subinterval of \(t>0\). Also \(G'(1)=0\) exactly. On a fixed neighborhood of \(1\), \(G''(t)\gg r\), so \(G(t)-G(1)\gg r(t-1)^2\); on the remaining compact portions of \([a/r,8]\), \(G(t)-G(1)\gg r\). For \(t\ge8\) the first term in \(G\) is positive, whence \(G(t)-G(1)\gg rt\). These estimates give an integrable bound on the whole ray. In the kernel correction, \(|e^{2i\pi wt}|\le e^{-c r}\) for \(t\ge a/r\). The resulting error is \(O_j(e^{-c' r}|A|e^{-G(1)}|h(w)|^j)\) for some \(c'>0\), since \(|h(wt)|\ll |h(w)|\) on the ray. Thus the leading term is twice the real part of
\[
 w\int_{a/r}^{\infty}(-h(wt))^j e^{\phi(t)}\,dt .
\]

For the local integral, \(\phi'(1)=0\), \(-\phi''(1)=Q\) and \(\Re Q\gg r\). The third and fourth derivatives of \(\phi\) are \(O(r)\) on a fixed neighborhood of 1. The amplitude divided by \((-h(w))^j\) is 1 at \(1\) and has bounded first and second derivatives there. Restrict first to the symmetric window \(|s|=|t-1|\le r^{-2/5}\); the tail is \(O_j(r^B e^{-G(1)-c r^{1/5}}|h(w)|^j)\) even after multiplication by \(w\), for a fixed \(B\). Taylor expand the amplitude to first order, and \(e^{\phi(1+s)-\phi(1)+Qs^2/2}\) through its cubic term. The linear and cubic terms integrate to zero against the even Gaussian. Errors against \(e^{-\Re Q\,s^2/2}\) are bounded by a constant times \(s^2+r s^4+r^2 s^6\). Their integrals are \(O(r^{-3/2})\); extending the leading Gaussian to the whole line contributes \(o(r^{-3/2})\). The complex Gaussian integral is \(\sqrt{2\pi/Q}\), with the branch specified above. This proves the stated error including \(j=1\), independently of differentiating any asymptotic remainder. See also the [NIST saddle-point reference](https://dlmf.nist.gov/2.4.iv).

## 3. Crossings, spacing, and a numeric check

Choose \(\Theta(R)=\Im\Psi_R(w)+\arg A\) continuously, with \(\arg A\to3\pi/8\), and \(E(R)=2|A|e^{\Re\Psi_R(w)}\). Since the spatial derivative of the phase vanishes at \(w\), differentiation in \(R\) gives \((\Psi_R(w_R))'=-h(w)\), and \(A'/A=O(R^{-1})\) by the implicit equation. Thus
\[
 \Theta'=\Im(-h(w))+O(R^{-1})
       \sim \frac12\sqrt{\frac{\pi\log R}{R}}>0 .
\]
Using the formulas for \(j=0,1\) and \(E'/E=\Re(-h(w))+O(R^{-1})\) yields
\[
 \frac{D}{E}=\cos\Theta+O(r^{-1}),\qquad
 \left(\frac{D}{E}\right)'=-\Theta'\sin\Theta+O(\Theta'/r).
\]
Indeed \(R^{-1}=O(|h(w)|/r)\) and \(|h(w)|\asymp \Theta'\). On each sufficiently late phase window of radius \(1/10\) about \((k+\tfrac12)\pi\), the normalized function changes sign and has derivative of fixed nonzero sign. Outside those windows it does not vanish. At the unique crossing the phase differs from the midpoint by \(O(1/r)\), which prices the error in \(R\) as \(O(1/\log R)\) relative to that phase midpoint. Hence the count up to \(T\) is \(\Theta(T)/\pi+O(1)\); consecutive crossings near \(R\) are \( (2+o(1))\sqrt{\pi R/\log R}\) apart.

As an independent floating-point check on the local approximation, integrate the scaled complex integrand \(e^{\Psi_R(wt)-\Psi_R(w)}/(1-e^{2i\pi wt})\) by composite Simpson rule on \(0.1\le t\le4\), with 12,000 equal subintervals. Multiply by \(w/A\). At \(R=1000,4000,16000,64000\) the complex ratios of this truncated saddle integral to its leading prediction were about \(1.001312+0.001051i,\ 1.000598+0.000498i,\ 1.000275+0.000235i,\ 1.000128+0.000112i\). These do not certify the theorem; they check its complex prefactor without losing the signal to real-axis cancellation.

## Archive bridge

The repo's [initial entire-deformation calculation](https://github.com/eliottcassidy2000/math/commit/c51b54ef161e5464fc09247a878da26ca6dfc728) used the contour anchored at \(1\) for numerical work and a near-coincidence at \(C(1)\). The [June cancellation notebook](https://github.com/eliottcassidy2000/math/commit/416280ed806e8c35ec7a1206295db3883630bc85) used a different alternating sum, for lonely-runner coverage, to ask what survives cancellation. Here the answer is explicit: a boundary constant and a single conjugate pair of saddles. In contrast to the recent occupied-level problem, the third and higher odd modes are separated by a strict exponential gap rather than tied with the leading mode. The cut at a small fraction of the saddle radius is important: a vertical contour through the saddle can leave a misleadingly large finite boundary.
