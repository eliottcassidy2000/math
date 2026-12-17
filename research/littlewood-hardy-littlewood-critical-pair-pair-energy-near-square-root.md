# A continuous pair–pair kernel gives near-square-root twin-count recovery

The [dyadic pair–pair Green energy](https://github.com/eliottcassidy2000/abstract-structures/blob/fbb3869bcf3245ddfadaa2edbd8728ec645c7b5c/abstract-concepts/hardy-littlewood-dyadic-pair-pair-green-energy.md) replaces all internal samples by one nonnegative statistic per octave. Its kernel has Fourier weights 1/m² and sharp cube-root count recovery. A positive-definite kernel closer to critical summability improves this to a sharp near-square-root rate, still using **one bounded four-prime aggregate per octave**.

On a dyadic block put the mass (log p)²/p at logarithmic phase u_p of every twin start, with total T and target T_*=2C₂ log 2. Fix α>0. Take the real even circle kernel with Fourier weights
```
K̂(0)=0;   K̂(m)=1/[|m| (log(e|m|))^(1+α)]  for m≠0.
```
The series is absolutely summable, so K is continuous and bounded. Let E=(T−T_*)²+∬K(x−y)dμ(x)dμ(y). Equivalently E=(T−T_*)²+Σ_(m≠0) K̂(m)|μ̂(m)|². As E tends to zero, every internal arc discrepancy from the target is
```
O_α( √E [log(2/E)]^(1+α/2) ).
```
The log exponent is sharp for this kernel over nonnegative smooth counting models. The mass term can be folded into a single positive-definite kernel by adding its zero mode and centering the measure at T_* times Haar measure.

## Upper bound and arithmetic transfer

For a positive measure, the interval discrepancy inequality from [Selberg–Vaaler trigonometric bounds](https://doi.org/10.1090/S0273-0979-1985-15349-2) gives
```
sup_I |μ(I)−T|I|| ≪ T/N + Σ_(1≤m≤N)|μ̂(m)|/m.
```
The interval endpoint convention can be handled by taking one-sided limits. Apply Cauchy–Schwarz with the energy weights:
```
Σ |μ̂(m)|/m ≤ √E · [Σ_(1≤m≤N)(log(em))^(1+α)/m]^(1/2)
               ≪ √E · (log(2N))^(1+α/2).
```
As T is bounded when E is small, choose N=ceil(E^(−1/2)). Replacing T by T_* contributes only another √E.

For actual twin counts the diagonal Σ_p w_p²K(0) is o(1) even on the trivial bound for the number of starts, so the main quadratic term is a genuine signed parallel-four-prime aggregate with a bounded pair kernel. Applying partial summation across octaves as in the Green-energy argument shows that E→0 is equivalent to the Hardy–Littlewood main term and to the subquadratic triangle deficit. Conversely the main term gives each fixed Fourier coefficient tending to zero; bounded total mass and summability give E→0 by dominated convergence. No cancellation estimate for the signed prime aggregate is claimed.

## Sharpness on positive measures

On the circle let
```
F_N(x)=a_N Σ_(m=1)^N [(log(em))^(1+α)/m] cos(2πmx),
a_N=c/[N (log(eN))^(1+α)].
```
For fixed small c, its derivative has uniform norm at most T_*/2. Thus μ_N=(T_*+F'_N) dx is a positive measure of exactly the target mass. The mean-zero primitive is F_N, and its range is at least its value at zero, ≍a_N (log N)^(2+α), so some arc has at least that discrepancy. The energy is ≍a_N² (log N)^(2+α), as is seen by inserting m²|F̂_N(m)|² in the energy. Thus the ratio of arc discrepancy to √E is at least a constant times (log N)^(1+α/2). Since log(1/E) ≍ log N, this matches the upper estimate.

The normalized squared deficit can consequently be bounded by order E[log(2/E)]^(2+α) plus initial and rounding terms when neighboring block errors are uniformly bounded by E. This is a quantitative comparison for the new statistic, not the open assertion that its prime values vanish.
