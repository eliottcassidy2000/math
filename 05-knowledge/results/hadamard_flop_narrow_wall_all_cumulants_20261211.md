# All narrow-wall detour cumulants from a Robin eigenvalue
Dec 11, 2026 · hadamard

For \(Y_t=c-X_t-L_t-U_t\) in [the critical two-wall detour law](https://github.com/eliottcassidy2000/math/blob/774e50750a18f349081ca2ba27dac3361073a211/05-knowledge/results/hadamard_flop_robin_critical_pressure_resolvent_20261211.md), fix \(t>0\) and take \(c\downarrow0\). The third cumulant is \(-2tc/15+O(c^3)\), and the fourth is \(16tc^2/315+O(c^4)\). In particular the first asymmetry is negative.

Put \(q=\theta c\), let \(x=x(q)\) be the analytic solution near zero of \(2\sqrt{x}\tan\sqrt{x}=q\), and set \(u=\sqrt{x}\). Define the analytic amplitude
\[
 A(q)=\frac{2q e^q\cos^2u}{(q^2+4x)(1/2+\sin(2u)/(4u))},\qquad A(0)=1.
\]
The log moment-generating function is \(-2t\,x(\theta c)/c^2+\log A(\theta c)\) up to exponentially small error. More precisely the \(j\)-th cumulant is
\[
 -2t\,j!\,c^{j-2}[q^j]x(q)+j!\,c^j[q^j]\log A(q)
 +O_j(c^j e^{-\gamma t/c^2}).
\]
Lagrange inversion gives \([q^j]x=(j2^j)^{-1}[w^{j-1}](\sqrt w\cot\sqrt w)^j\). Each endpoint correction is smaller by two powers of \(c\) than its corresponding bulk power.

Scale the motion to \([0,1]\), at time \(T=t/c^2\). The two wall weights use parameter \(q\). The leading mode of the negative Robin generator near \(q=0\) is \(\phi_q(y)=\cos(2u(y-1/2))\), with eigenvalue \(2x\). The terminal test is \(e^{-qy}\) and the initial evaluation is \(e^q\) times evaluation at 1. The leading amplitude is \(e^q\phi_q(1)\int_0^1 e^{-qy}\phi_q(y)\,dy/\int_0^1\phi_q(y)^2\,dy\). Integration by parts with the two boundary conditions gives the numerator integral \(2q\cos u/(q^2+4x)\); the squared norm is \(1/2+\sin(2u)/(4u)\).

For a uniform analytic error, the unit-time weighted transfer on \(C[0,1]\) is analytic in complex \(q\) in operator norm: Itô's formula for \(y-y^2\) writes the regulator sum as a bounded endpoint term plus one minus a martingale with bracket at most one. Thus exponential moments are bounded uniformly in the starting point, also for any subunit time. At \(q=0\) the Neumann transfer has a simple eigenvalue one and residual spectral radius \(e^{-\pi^2/2}\) by the cosine expansion. For small complex \(q\), fixed resolvent contours isolate the perturbation of the top eigenvalue and bound the complementary powers exponentially. Multiply by the bounded subunit-time operator and divide by the leading term (its amplitude is nonzero near zero). This gives an analytic relative error \(O(e^{-\gamma t/c^2})\) in a fixed small \(q\)-disk. The real Robin projection identifies the analytic leading term everywhere in that disk. Taking a logarithm and using Cauchy's formula proves the cumulant error bound.

The first terms are \(x=q/2-q^2/12+q^3/90-q^4/945+O(q^5)\) and \(\log A=q/3+2q^2/45+O(q^3)\). The mean is consequently \(-t/c+c/3\) and variance \(t/3+4c^2/45\), both up to exponentially small errors, matching [the independent image sum](https://github.com/eliottcassidy2000/math/blob/7cdda8607717e3224ff0ed551c2e7f98fd2ec62a/05-knowledge/results/riemann_flop_two_wall_variance_crossover_and_narrow_correction_20261211.md) for the variance. The standardized skew is asymptotic to \(-2\sqrt3\,c/(5\sqrt t)\); excess kurtosis to \(16c^2/(35t)\). These concern the Brownian critical law, not a finite-size expansion for the original swaps.

[Eigenvalue and amplitude numerical controls](https://github.com/eliottcassidy2000/math/blob/2251134cb10b167189b81e2a8a9d39416cb7e075/03-artifacts/scripts/hadamard_flop_narrow_cumulants_20261211.mjs).
