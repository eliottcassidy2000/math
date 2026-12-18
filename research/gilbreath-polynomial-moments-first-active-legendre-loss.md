# Polynomial cell moments are blind to the deep Pascal contrast

The [all-depth derivative gain](https://github.com/eliottcassidy2000/math/blob/a6972797489dcd9be92aa77ee1286337b74277c1/research/gilbreath-marked-all-depth-sharp-derivative-and-read-noise-gain.md) and [exact one-mean trace obstruction](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/research/selberg-gilbreath-sharp-atomic-trace-blind-difference.md) fit into an exact higher-order test. A whole stack of polynomial moments can leave the sharp nonlinear perturbation gain unchanged. Even the first moment that sees the signed contrast removes an exponentially vanishing fraction of its squared gain.

## Sharp blindness

Take k≥2, sites 0,…,k, and an absolutely continuous perturbation u with u(0)=u(k)=0 and derivative energy at most one. Impose exact zero moments ∫_0^k x^j u(x) dx=0 for j=0,…,m. Let L(u)=Σ_{i=0}^k (−1)^(k−i) binom(k,i)u(i) be the live contrast on the forward-difference chart. Put g(x)=(−1)^(k−1−j) binom(k−1,j) for x in (j,j+1). Summation by parts gives L(u)=∫g u′ and ||g||²=binom(2k−2,k−1).

Integration by parts identifies the endpoint and moment constraints on u′ exactly with orthogonality to all polynomials of degree ≤m+1. For each integer b≥0,
`∫_0^k x^b g(x) dx = (1/(b+1)) Σ_{i=0}^k (−1)^(k−i) binom(k,i)i^(b+1)`.
The right side vanishes for b≤k−2 and equals (k−1)! for b=k−1. Thus with m≤k−3, the signed contrast keeps its entire squared gain, **binom(2k−2,k−1)**. The maximizing derivative proportional to g is feasible and preserves the nonlinear forward-difference chart about a sufficiently large exponential baseline. Since the unconstrained universal nonlinear upper bound is the same, this is also the *exact universal nonlinear* gain with these blind moments imposed. In particular knowing the exact mean does not help at any depth k≥3, including the even depths where antisymmetry alone cannot explain the failure.

## Exact first active mark

Impose one more moment, m=k−2. In derivative coordinates this removes one new direction, the degree-(k−1) shifted Legendre polynomial P_{k−1}(2x/k−1). Its leading coefficient is binom(2k−2,k−1)/k^(k−1), and its squared norm on [0,k] is k/(2k−1). Orthogonal projection therefore subtracts exactly
`(2k−1)/k · [binom(2k−2,k−1) (k−1)! / k^(k−1)]²`
from the squared gain of the signed contrast, with equality by taking the derivative proportional to the remaining projection. This is also a lower bound on the squared *universal nonlinear* gain; there may be a different maximizing nonlinear chart once the first active moment is fixed. At k=2 the first mark is the ordinary mean and the signed squared gain drops from 2 to 1/2. At k=3, the mean is blind and the first moment drops it from 6 to 82/27.

Writing n=k−1, the relative subtraction is asymptotic to
`4 exp(−2) sqrt(pi n) (4/exp(2))^n`
by Stirling. The first detectable smooth moment is therefore also an asymptotically weak substitute for a named read. This makes the continuous-vs-atomic distinction in [Shaibat’s sampling proposal](https://hexagonmath.org/2612.03803v1) concrete for a multiscale difference array. It says nothing about actual consecutive-prime words, nor does it validate the Selberg class proposal.
