# The typical three-flip fraction has a discrete limit law

Let R(D) be the proportion of endpoints reachable in at most three flips on odd wheel D. The [mean and extremal-constant calculation](https://github.com/eliottcassidy2000/math/blob/374efe60e27116e6006dc44d7b359310f2e37ab9/research/gilbreath-wheel-extremal-constant-and-average-three-flip-density.md) extends to a full law: sample D uniformly from the odd integers up to X and send X to infinity. Independently for each odd prime let V_p have distribution Pr(V_p=a)=(1−1/p)p^(−a), a≥0. Put u_p(a) equal to the local ordered-triple admissible fraction from the closed histogram. Then the limiting random variable is
```
Z = u₃(V₃) · ∏_(p≥5 inert) u_p(V_p).
```
It is **purely atomic on positive rational numbers**, even though its support accumulates at zero. Almost surely only finitely many factors differ from 1, because away from 3 a change needs V_p≥2, and Σ p^−2 converges. Hence the formula is a finite randomly activated product, not a continuous density. Its atom at 1 is (2/3)∏_(p≥5 inert)(1−p^−2). The support approaches zero by activating arbitrarily many inert primes at suitable depths, using the already proved extremal estimate. Every finite activation pattern has positive probability because the probability of no other activation is a convergent positive product.

For each fixed real t, including negative t, the normalized empirical t-th moment converges to
```
∏_(p relevant) (1−1/p) Σ_(a≥0) u_p(a)^t p^(−a).
```
In particular all inverse moments exist. One can therefore compute the variance by taking t=2 and subtracting the square of the known mean, without pretending that the mean represents most wheels.

## Proof including the negative moments

For a fixed finite set of primes, the joint valuation laws converge by CRT, first with valuations capped and then by the geometric tails. A prime p>Y can change the unramified part only if its square divides D. Among odd D≤X, the union of these events has probability O(Σ_(p>Y) p^−2 + X^(−1/2)) by counting multiples and noting that p≤√X. Thus the finite-prime products converge in distribution to Z. The distinctness correction R(D)−U(D)=O(1/D) has no effect on that distribution.

To pass any negative moment −t (t>0) to the limit, use uniform integrability. The ordered-triple fraction satisfies U(D)≥(5/6)∏_(p inert, p²|D) p/(p+1). Consequently
```
U(D)^(−2t) ≤ (6/5)^(2t) ∏_(p inert)[1 + c_p 1_(p²|D)],
c_p=(1+1/p)^(2t)−1=O_t(1/p).
```
Expand over squarefree d. The proportion of odd integers ≤X divisible by d² is O(1/d²) if d²≤X, and zero otherwise. The empirical right-hand mean is thus bounded by a constant times ∏(1+c_p/p²), which converges. The previously proved lower bound U(D)≫1/√log log D and the O(1/D) distinctness correction give R(D)≥U(D)/2 for all sufficiently large D, so the same uniform bound holds for R(D)^(−2t). The finitely many odd wheels D≥11 below that threshold all have positive R(D). This proves uniform integrability and gives moment convergence. Positive moments are bounded directly. The Euler factors for the limiting variable follow by independence and the same integrability bounds.

This is a distribution of residue-wheel reset efficiency, not a distribution of primes or a claim about the Gilbreath wall.
