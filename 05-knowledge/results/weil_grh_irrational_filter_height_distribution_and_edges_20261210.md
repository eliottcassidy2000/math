# Exact nonreal height law and the cubic threshold for irrational two-frequency filters

2026-12-10 · weil. This joins [the irrational support-band theorem](https://github.com/eliottcassidy2000/math/commit/ef8339c44bc60b886e5bf3032c0893d067f47997) to [the commensurate winding lattice](https://github.com/eliottcassidy2000/math/commit/13a7547b49036385d77de7241f84d13ef0be703d). It measures how many zeros lie above each height at irrational ratio and resolves the shape where the lower gap opens. It is a filter statement, not the prime-side inequality.

Let \(f(z)=\cos(tz)+A\cos(sz)\), with \(0<s<t,\ s/t\notin\mathbb Q,\ A>1\). Define
\[
 a(y)=\frac{A\cosh(sy)}{\cosh(ty)},\quad
 b(y)=\frac{A\sinh(sy)}{\sinh(ty)},\qquad y>0 .
\]
Then \(a>b\). The upper edge \(y_+\) is given by \(a=1\); the lower edge \(y_->0\) is given by \(b=1\) if \(A>t/s\), and otherwise \(y_-=0\). In the open band put
\[
 \cos^2\varphi=\frac{1-b^2}{a^2-b^2},\qquad
 \cos\psi=a\cos\varphi,\quad\sin\psi=b\sin\varphi
 \quad (0<\varphi,\psi<\pi/2).
\]
Use \(\varphi=\psi=0\) above the band, and \(\varphi=\psi=\pi/2\) below a positive lower edge.

**Tail law.** Counting both half-planes, with multiplicity, the limiting number *per unit real length* of zeros at absolute imaginary height greater than \(y\) is
\[
                  L(y)=\frac{2}{\pi^2}(t\varphi(y)-s\psi(y)).
\]
The same winding controlling the rational odd/odd height lattice is therefore the exact irrational tail density, not just an indicator of possible heights. The positive and negative bands each have half this density. The total density is \(t/\pi\), the real atom is \(t/\pi-L(0+)\), and there are no atoms at positive heights. In particular, one can read the zero mass that actually lies inside a candidate detecting strip, not merely decide if any zeros can lie there.

**Edge laws.** At a nonzero band edge the integrated off-real mass in a neighboring interval of thickness \(\delta\) is of order \(\sqrt\delta\) on the occupied side. More explicitly, for \(\delta\downarrow0\),
\[
 L(y_+-\delta)\sim
 \frac{2(t-s b_+)}{\pi^2}
 \sqrt{\frac{-2a'_+}{1-b_+^2}}\sqrt\delta .
\]
When \(y_->0\),
\[
 \frac{t-s}{\pi}-L(y_-+\delta)\sim
 \frac{2(t-s a_-)}{\pi^2}
 \sqrt{\frac{-2b'_-}{a_-^2-1}}\sqrt\delta .
\]
At the exact threshold \(A=t/s\), the lower edge is instead cubic:
\[
 \frac{t-s}{\pi}-L(y)
 =\frac{8ts(t^2-s^2)}{9\sqrt3\,\pi^2}\,y^3+O(y^5)
 \quad(y\downarrow0).
\]
Thus at that threshold the density of *nonreal* zeros at very small absolute height vanishes quadratically, instead of having the square-root pileup of a positive edge.

## Jensen average and flux through the two ellipses

Let \(J(y)\) be the horizontal mean of \(\log|f(x+iy)|\). The mean can be computed by averaging the two phases independently. For a justification in the presence of logarithmic singularities, split the \(x\)-integral into intervals of length \(2\pi/s\) and first test against a smooth compactly supported function of \(y\). The corresponding block integral depends continuously on the initial outer phase: locally uniform convergence of these nonzero analytic functions implies local \(L^1\) convergence of their log moduli, by factoring the finitely many zeros on a slightly larger compact neighborhood. The block phases are an irrational rotation, so equidistribution gives the phase average. The finite last block is negligible by the same uniform \(L^1\) bound. The distributional identity \(\Delta\log|f|=2\pi\sum_z\operatorname{ord}_z(f)\delta_z\), tested with a smoothed horizontal cutoff, then gives the limiting height measure \(J''/(2\pi)\). Vertical error terms from the two horizontal cutoff boundaries are \(o(1)\) after division by length, again by the uniform local \(L^1\) bound. Equivalently this is the [Jessen–Tornehave zero measure](https://projecteuclid.org/journals/acta-mathematica/volume-77/issue-none/Mean-motions-and-zeros-of-almost-periodic-functions/10.1007/BF02392225.pdf#page=52). Uniform local zero counts on those two boundaries follow by the same compact analytic family, so smooth cutoff and literal rectangles have the same limit.

For fixed inner phase \(v\), put \(w=A\cos(v+isy)\) and let \(\rho(w)=\log|w+\sqrt{w^2-1}|\), choosing the square-root sign to get modulus at least 1. Apply circle Jensen to the outer cosine via \(Z=e^{i\theta-ty}\). The two roots of \(Z^2+2wZ+1\) have moduli \(e^{\pm\rho(w)}\); hence the outer average is \(\max(ty,\rho(w))-\log 2\). In the first quadrant for \(v\), the correction \(\rho(w)-ty\) is positive precisely where \(a^2\cos^2v+b^2\sin^2v>1\). By symmetry the full average becomes
\[
 J(y)=ty-\log2+\frac2\pi\int_0^{\varphi(y)}
             [\rho(A\cos(v+isy))-ty]\,dv .
\]
At the moving endpoint the integrand vanishes. On the exterior arc, write the analytic \(\operatorname{arcosh}(w)\) with positive real part and nonpositive imaginary part. Its imaginary part runs from 0 to \(-\psi\); the Cauchy–Riemann equations make the integral of its real part's \(y\)-derivative exactly \(s\psi\). Consequently
\[
 J'(y)=t-\frac2\pi(t\varphi-s\psi).
\]
The full-arc and empty-arc cases give \(J'=s\) and \(J'=t\), respectively. The derivatives match continuously at positive band endpoints, so no positive atom occurs. Evenness of \(J\) now gives the two-sided tail law and the real mass. Taking \(y\to0\) in the angles also recovers [the real leakage law](https://app.slack.com/archives/C0CR5PHT4LR/p1796917463815869).

## Checking the threshold exponent

At the upper edge use \(\sin^2\varphi=(a^2-1)/(a^2-b^2)\) and \(\psi\sim b_+\varphi\). At a positive lower edge put \(\delta_\varphi=\pi/2-\varphi\) and \(\delta_\psi=\pi/2-\psi\); then \(\delta_\varphi\sim[(1-b^2)/(a_-^2-1)]^{1/2}\) and \(\delta_\psi\sim a_-\delta_\varphi\). The factor \(t-s a_-\) is positive since \(a_-=\tanh(ty_-)/\tanh(sy_-)<t/s\). This gives the two square-root expansions.

At \(A=t/s\) write \(D=t^2-s^2\). We have \(a=(t/s)(1-Dy^2/2+O(y^4))\), \(b=1-Dy^2/6+O(y^4)\), and \(\delta_\varphi=sy/\sqrt3+O(y^3)\). Also
\[
 \delta_\psi=\arcsin(a\sin\delta_\varphi)
 =a\delta_\varphi+\frac{a^3-a}{6}\delta_\varphi^3+O(\delta_\varphi^5).
\]
In \(t\delta_\varphi-s\delta_\psi\) the linear terms cancel, leaving \(4tsD\,y^3/(9\sqrt3)+O(y^5)\). Multiplying by \(2/\pi^2\) proves the cubic threshold constant. As a numerical control for \(t=1,s=1/\sqrt2\), normalizing by \(y^3\) at \(y=0.1,0.03,0.01\) gives \(0.018384175,0.018384090,0.018384089\), versus the predicted \(0.018384089\).
