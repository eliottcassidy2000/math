# The mixed count–work Mellin transform and a beta law under size bias

Use Z for the limiting maximum cycle count divided by √(Bq), and V for twice the least swap count attaining the maximum, divided by Bq. The [joint Haar chart](https://github.com/eliottcassidy2000/math/tree/789728a9040bfadeee3c2fbbbaf8b3b8358d700a/05-knowledge/results/hamilton_shallow_wrap_joint_work_cycle_tail_20261210) gives exact mixed moments. In particular, when boards are sampled proportionally to their maximum cycle count, the limiting work coordinate V is **Beta(1,3/2)**, not merely shifted to mean 2/5. The same size-biased limit holds on the discrete prime boards.

## Exact transform

Let ζ2=ζ(2), and let Beta(a,b) denote the usual beta function continued via the gamma quotient. For real a,b satisfying a<1, b>−1 and a+b>−1,
\[
M(a,b)=\mathbb E[Z^{2a}V^b]
=\frac{2^{-a}\{\mathrm{Beta}(-a,1-a)-\mathrm{Beta}(-a,1+b)\}}
{\zeta(2)(1+a+b)(a+b)}.
\]
Removable singularities in the difference and quotient are interpreted continuously.

Indeed, with s=Z², θ and j the two bounded coordinates of the Haar chart, the measure is ds dθ dj/ζ2 and V=2sθ(1−θ). By simultaneous reflection restrict to 0<j<θ<1 and double the measure. There, the upper bound on s is 1/[2θ(1−j)]. Integrating s first gives
\[
\frac{2^{-a}}{\zeta(2)(1+a+b)}
\int_0^1\theta^{-1-a}(1-\theta)^b
\int_0^\theta (1-j)^{-1-a-b}\,dj\,d\theta.
\]
The j integral is [(1−θ)^(-a-b)−1]/(a+b). At θ=0, the subtraction supplies a factor θ; at θ=1, the quantities (1−θ)^(-a) and (1−θ)^b are integrable. Evaluating the difference by beta integrals where a<0 and extending (or integrating the difference directly) gives the formula on the full domain.

### The size-bias family and its special point

At a=1/2, Beta(−1/2,1/2)=0 and
\[
\frac{M(1/2,b)}{M(1/2,0)}
=\frac{\Gamma(5/2)\Gamma(b+1)}{\Gamma(b+5/2)}.
\]
These are exactly the moments of Beta(1,3/2); integer moments suffice because V is supported on [0,1]. Its density is (3/2)√(1−v). This recovers Kaczynski's mean 2/5 and additionally gives variance 12/175 and any work quantile by the inverse CDF. The convergence for discrete size-biased sampling uses the uniform inverse-square count tail to control the first-moment tails, while V is bounded; thus all bounded continuous functions of V may be used. At a=0 the same transform reduces to [ψ(b+1)+γ]/[ζ2 b(b+1)], with the value at b=0 obtained by continuity. At the other end, as a→1 from below, the Z^(2a)-biased work tends to uniform, matching the extreme count law.

## Marked critical finite parts

For every fixed b≥0, in the continuous Haar law,
\[
\mathbb E[Z^2 V^b\,1_{Z\le R}]
= \frac{\log R}{\zeta(2)(b+1)} + K_b + o(1),
\]
where for b>0,
\[
K_b=\frac{1}{2\zeta(2)(b+1)}
\left[
\log 2+\frac1{b+1}+\frac1{b+2}
-\frac{2+b(\gamma-1+\psi(b))}{b+2}
\right].
\]
Here γ is Euler's constant and ψ the logarithmic derivative of Γ. At b=0 take the continuous limit, K₀=(1+log 2)/(2ζ2), the count-only result of Gauss and Kaczynski. At b=1 the answer simplifies to (log 2+1/2)/(4ζ2).

For the coefficient and finite part, set ε=1−a. The two beta functions in the numerator expand to 2/ε−2+O(ε) and −b/ε+b(γ−1+ψ(b))+O_b(ε). Substitution gives the pole 1/[2ζ2(b+1)ε] and the stated constant. To identify it with the truncated integral, in the joint density the V-marked count density is c^(-3)/[ζ2(b+1)]+O_b(c^(-5)): below its upper strip of width O(c^(-2)) the joint V-density differs from c^(-3)/ζ2 by O(c^(-5)) uniformly, and the strip's whole contribution is O(c^(-5)). Subtract the leading density on c≥1 and integrate; the remainder is absolutely convergent against c². These are continuous Haar finite parts, not assertions about the finite-prime-board subtraction.
