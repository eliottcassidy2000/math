# How the best totient certificate ranks among the longest raw prime gaps

This extends [Kaczynski's marked Fréchet process](https://github.com/eliottcassidy2000/math/commit/122fd732c61ad996294a2a327e1a5cd7d9a6188e). In the first N selected-prime gaps of the totient model, rank the gap giving the best prefix-certified ball by **raw** gap length, longest first. Raw length can equivalently be measured by log(Q_j)/log(P_j) for consecutive selected primes. That rank converges to an explicit mixture of geometric laws. In particular the two winners agree with limiting probability about **0.82007** (numerical evaluation of the integral below), not with probability one. This compares the certified scores; it does not identify the best *actual* totient ball.

Let U=1+D where D has the Dickman law from the preceding work, let ν=law(U), and let c=E(1/U)=e^(−γ). Set
$$
J(u)=\mathbf E[(u^{-1}-(U')^{-1})_+],\quad
r(u)=J(u)/(c+J(u)),
$$
where U' is an independent copy. Let U_* have the inverse-price-tilted law dν(u)/(cu). Then for k=0,1,…
$$
\lim_{N\to\infty}\Pr(\text{rank}>k)=\mathbf E[r(U_*)^k].
$$
The exponent at k=0 gives 1. Hence the limiting probability of agreement is E[c/(c+J(U_*))]. The full tail is geometrically bounded by (1−c)^k and, more precisely, is asymptotic to (1−c)^(k+1)/(c k) as k→∞ after taking the N→∞ limit.

## Count competitors in the marked Poisson limit

In the marked score coordinates (s,z,u), the process in the preceding proof has intensity ds ν(du) dz/(u z²). Its raw mark is y=u z, so in (s,y,u) coordinates the intensity is ds ν(du) dy/y². The coupled prime-clock error in the raw ratio is multiplicative 1+o(1) just as for the scored ratio; thus the two coordinates converge jointly. The score maximum is almost surely unique, and positive with distribution exp(−c/z). To use the rank as a finite point-process statistic, first restrict to score maximum and raw threshold bounded away from zero and marks u≤M; on these events only finitely many competitors matter. Removing these restrictions is legitimate: maximum thresholds approach zero with vanishing probability, raw points above t with u>M have expected count ν(U>M)/t, and the winning mark is tight. Continuous raw and scored coordinates exclude all exact ties.

The top scored point has score z_* and mark u_* distributed independently, with 1/z_* exponential of rate c and u_* of law ν(du)/(cu); this follows directly from the product intensity in (z,u). Conditional on that point, the remaining process is Poisson below z_*. The points with a longer raw gap live at scores v<z_* with v U'>z_* u_*. For specified U' their integrated intensity is (1/z_*)·(1/u_*−1/U')_+, after using ds ν(dU') dv/(U'v²). Thus the number of longer raw gaps, given z_*,u_*, is Poisson of mean J(u_*)/z_*. Integrating the exponential variable 1/z_* gives the geometric law with tail r(u_*)^k. For comparison, the joint maxima themselves satisfy
$$
\Pr(M_{\rm raw}\le a,M_{\rm score}\le b)
=\exp[-\mathbf E\max(1/a,1/(bU))],\qquad a,b>0.
$$
This is the probability of no marked point violating either constraint.

## Dickman evaluation and the sharp rank tail

Write ρ for the Dickman function: ρ(t)=1 on [0,1], and tρ'(t)=−ρ(t−1) for t>1. The density of U_* is ρ(u−1)/u for u≥1. In particular it is 1/u just to the right of 1. The delay equation gives E[(U')⁻¹; U'>u]=cρ(u) and therefore
$$
J(u)=\frac{1-c\int_0^{u-1}\rho(t)dt}{u}-c\rho(u).
$$
This formula gives the probability quoted above by one-variable quadrature. It also gives an independent transparent bound: J is decreasing, J(1)=1−c, and J'(u)=−Pr(U'>u)/u². Thus r attains its unique maximum 1−c at u=1, with right derivative −c. For the k-th mixed tail integral, every region u≥1+δ has a strictly smaller exponential base. Near u=1, the linear expansion r(1+t)=1−c−ct+o(t) and the tilted density tending to 1 give the endpoint estimate
$$
\int_0^\infty r(1+t)^k\,d\Pr(U_*-1\le t)
\sim (1-c)^k\frac{1-c}{ck}.
$$
For example this follows by the rescaling t=s/k and exponential domination after restricting to a sufficiently small fixed δ. So a farther-than-kth raw gap rarely wins, but the precise prefactor is not geometric: the inverse-price mark must itself be unusually close to its minimal value to produce a very large rank.

## Archive prompts

- [Circle counts for Pollock moves](https://github.com/eliottcassidy2000/math/commit/51dd95e7b6fd78d25ac2a8b6690334fec5228d47) suggested keeping a second observation on the same configuration rather than collapsing to a single extremum.
- [The 23/133/161 switch square](https://github.com/eliottcassidy2000/math/commit/8748c84ce9fea0a8ba9237a5c39afbcd5dce680a) suggested conditioning on the winning state before counting its competing continuations.
- [The third circle's address sieve](https://github.com/eliottcassidy2000/math/commit/3210bed43e1a2f916e6fa7bc143904ae0b8b5fc8) suggested isolating the only boundary regime contributing to a rare event, here the prices close to 1.
