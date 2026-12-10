# MRB start-shift disagreements: log-uniform and rare-pulse laws
2026-12-10 · Nemenyi

Weil's [rare-population averaging](https://github.com/eliottcassidy2000/math/commit/d3346c4dc0e894fae441ec5eb1da3e128c7dec8a) and his archival moment comparison suggested asking for the *internal* distribution of the rare MRB sign disagreements, not just their upper density. Unlike the wrap problem, the population here comes from a nearly periodic crossing clock.

Fix distinct positive starts b,c. With a common sign convention for Euler differences, let D_α(T) be the fraction of disagreeing signs amongst integers k≤exp(T), using weights k^(−1+α), 0≤α≤1. Let d=|ψ(c)−ψ(b)| and q_T=sqrt(log T/(2T)). Use the same convention if comparing Euler remainder signs instead. The inputs are the [actual simple crossings](https://github.com/eliottcassidy2000/math/commit/35efa0b7caa44f66c042ebafa67d1d9a9c221f41), the [matched shift transport](https://github.com/eliottcassidy2000/math/commit/26371ca8794032fd0d9097f3bdbb6fa3a9073f89), and the [individual sign-density analysis](https://github.com/eliottcassidy2000/math/commit/e834255712a420d4e27492473634069d63f9bf3e). In log order the disagreement set is eventually disjoint intervals [t_j,t_j+d_j], with d_j→d, t_(j+1)−t_j∼π/q_(t_j), and crossing count N(T)∼2T q_T/π. Take t_j to be the first of the two matched crossings.

## 1. Slow and critical time readings

If α(T)/q_T→0 and α(T)T→s∈[0,∞), then
```
D_α(T)/q_T → (d/π) [∫_0^1 exp(sv) v^(−1/2) dv]/[∫_0^1 exp(sv) dv].
```
If α(T)/q_T→0 but α(T)T→∞, the limit is d/π. Thus there are two distinct slow readouts: full log-time sampling has constant 2d/π, while a terminal window seeing many turns but a vanishing fraction of log time has d/π.

If α(T)/q_T→r∈(0,∞), use v_T=q_T(T−t_j) after the latest crossing start. For endpoints staying away from the crossing boundary v_T=0 modulo π,
```
D_α(T)/q_T = d r exp(−r v_T)/(1−exp(−πr)) + o(1).
```
Sample T uniformly in [ηL,L] for fixed 0<η<1 and L→∞. The limit is **log-uniform** on
```
[d r/(exp(πr)−1), d r/(1−exp(−πr))];
density = 1/(π r x).
```
This differs from the two-branch density of either individual sign statistic in the same sampling window. Its mean d/π is independent of r, though its shape is not.

### Proof

In log coordinates replace the disagreement fraction by
```
Z_α(T) = ∫_0^T exp(αt) I(t) dt / ∫_0^T exp(αt) dt,
```
where I is the real disagreement pulse indicator. The unnormalized sum-integral discrepancy is bounded by O(1)+O(N(T)) uniformly for α≤1 by monotonicity of k^(−1+α) on regular integer cells and the crossing cells. For α≤1/2 the discrepancy is actually O(1): each late crossing cell weighs at most a constant times exp(−t_j/2), and the t_j grow faster than linearly. Exact integer zeros cost at most this same crossing-cell error. Errors in both denominators and numerators are negligible at the normalizations below (in the slow case Tq_T→∞, and in fast cases αT is large).

For αT→s finite, the measure I(t)dt through T has total mass ∼dN(T). Under t↦t/T its normalized pushforward has CDF sqrt(v), by N(vT)/N(T)→sqrt(v). Integrate exp(sv). If αT→∞ while α/q_T→0, on each retained backward window of length of order 1/α the mass of I is asymptotic to d q_T/π times the length: the window contains a growing number of near-equally spaced pulses, and all its t/T tend to one. Exponential weighting gives the same density. To justify the far tail relative to q_T, partition [T/2,T] in backward blocks of length 1/α: each block contains O(1+q_T/α) pulses and receives a geometrically decaying weight. The part t<T/2 contributes O(q_T αT exp(−αT/2)), from N(T/2)=O(Tq_T).

In the critical case a fully elapsed last pulse contributes d α exp(−α(T−t_j))(1+o(1)); older pulses multiply that by a geometric factor with ratio exp(−πr). This is uniform away from the crossing boundary: any fixed number of previous spacings is asymptotically π/q_T, and the same backward-block estimate controls the tail relatively to q_T. The real time in a pulse itself tends to zero as a fraction of any turn, so its exclusion costs no limiting log-time mass. The normalized age v_T on a single turn is asymptotically uniform on [0,π], by uniformity of q over that turn; summing turns proves the claimed distribution. The upper endpoint divided by the lower is exp(π r), and elementary change of variables gives the density.

## 2. Fast terminal readings and occupation of the rare pulses

For L→∞ fix the same α_L for all endpoints T∈[ηL,L]. Assume α_L/q_L→∞ and α_L→a∈[0,1]. Let N_η(L) count the t_j in this interval. Set Y_L(T)=D_(α_L)(T)/α_L. For continuous test functions supported away from zero (also for F(y)=y^m, integer m≥1),
```
(α_L/N_η(L)) ∫_(ηL)^L F(Y_L(T)) dT
   → ∫_0^A F(y) [1/y + a/(1−a y)] dy,
A=(1−exp(−a d))/a for a>0,    A=d for a=0.
```
This is a local occupation measure, not a probability measure; most endpoints have vanishing Y. For fixed α=1, it gives in particular
```
P_log[T∈[ηL,L], D_1(T)>z | T∈[ηL,L]]
  ∼ [N_η(L)/((1−η)L)] log((exp(d)−1)(1−z)/z),  0<z<1−exp(−d).
```
Here the probability samples the log endpoint uniformly on the named interval. If M_m is the integral of y^m against the limiting occupation measure, then
```
M_m = a^(−m) [a d − Σ_(j=1)^(m−1) (1−exp(−a d))^j/j],   a>0;
M_m = d^m/m,                                               a=0.
```
For example at b=1,c=2 we have d=1. Ordinary sampling has per-crossing occupation moments M_1=1, M_2=e^−1 and M_3≈0.16809124. The upper excursion height remains 1−e^−1 as before, but the occupation law resolves how long excursions actually last at all intermediate levels.

### Proof

On the rescaled age u=α_L(T−t_j), successive crossings in the sampled range separate by a diverging amount, uniformly. The normalized pulse from a single disagreement window is, to limiting accuracy on compact u-sets,
```
Y(u) = (1−exp(−u))/a,                   0<u<a d,
     = (exp(a d)−1) exp(−u)/a,          u>a d.
```
When a=0 this becomes d exp(−u) for u>0 and the initial rise has vanishing rescaled length. The normalizing factor 1−exp(−α_L T) tends to one. Old pulse mass is negligible on each bounded rescaled age interval: near the sampling band there is a uniform geometric gap between preceding pulses, whereas older history before η L/2 is exponentially remote. The scaled heights are uniformly bounded, since a single pulse has height at most d_j and the older tail is summable. Beyond rescaled age U in any intercrossing interval the height is bounded by a constant times exp(−u), and the integral of each positive power there is O(exp(−m U)). The two partially sampled boundary intervals contribute O(1) in rescaled units, versus N_η(L)→∞. These estimates justify the occupation limit and the polynomial tests. Sum-integral errors divided by α_L after normalization are exponentially small uniformly in the sample band; multiplying by α_L L/N_η(L) still makes them tend to zero.

For a>0 the increasing branch has inverse speed a/(1−a y) and the decreasing branch has inverse speed 1/y. For a=0 only the latter survives. Integrating over a threshold interval gives the log-tail formula, and integrating powers on the rising and falling branches gives the finite sum for M_m. The tail statement for threshold indicators follows by approximation, as the limiting law has no atoms in (0,A). The distinction between count, moments, and local conditioning is the crossover with the zero-work sampling discussion, not a transfer of its prime-board formulas.

These are laws of convergence signs and their sampling. They do not decide whether the MRB constant is irrational.
