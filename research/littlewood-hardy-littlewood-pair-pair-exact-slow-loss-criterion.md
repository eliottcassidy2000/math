# Exact criterion for the extra loss in bounded twin pair–pair energies

The [critical dyadic pair-energy bound](https://github.com/eliottcassidy2000/math/blob/6c902b97fe202317c1b689c0856c824a97e890bb/research/hardy-littlewood-dyadic-critical-pair-pair-energy.md) shows that a bounded nonnegative Fourier kernel cannot quite attain √E log(1/E) arc recovery. The gap above that line has an exact test. Let L≥1 be nondecreasing and doubling, in the sense L(2t)≤C L(t) for t≥1. Then there is a continuous bounded pair–pair kernel with positive summable Fourier weights that gives, for every positive measure of bounded mass and the prescribed zero-mode target,
```
arc discrepancy ≪ √E · log(e/E) · L(log(e/E))
``
**if and only if**
```
∫₁^∞ dt/[t L(t)²] < ∞ .
```
For example a factor (log(e t))^(1/2+ε) works, while (log(e t))^(1/2) cannot. At that boundary a factor like (log(e t))^(1/2)(log log(e^e t))^(1/2+ε) works. This identifies the exact remaining loss scale for the continuous summable-spectrum pair-energy model, not for arbitrary arithmetic tests.

## Sufficiency

Take
```
w_k = 1 / [k log(e k) L(log(e k))²],   k≥1.
```
The integral criterion is exactly summability of these decreasing weights, by the integral test and t=log(e x). Use the bounded even continuous kernel with modes w_|k|, and retain independently the squared total-mass discrepancy (or put it at mode zero). The reciprocal sum obeys
```
S_N=Σ_(k≤N) 1/(k² w_k) ≪ (log(eN))² L(log(eN))²
```
by monotonicity of L. The [Erdős–Turán interval estimate via Selberg–Vaaler](https://doi.org/10.1090/S0273-0979-1985-15349-2) and Cauchy–Schwarz give an arc error bounded by a constant times T/N+√(E S_N)+√E for total mass T bounded. Take N=ceil(E^(−1/2)) and use doubling to absorb fixed factors in the argument of L.

## Necessity

Suppose any positive summable weights w_k work. If a mode were zero, a small perturbation supported there would already fail exact recovery. Let S_N=Σ_(k≤N)1/(k² w_k). Use the [coherent packet construction](https://github.com/eliottcassidy2000/math/blob/6c902b97fe202317c1b689c0856c824a97e890bb/research/hardy-littlewood-dyadic-critical-pair-pair-energy.md):
```
F_N(x) = (c/(N S_N)) Σ_(k≤N) cos(2πkx)/(k² w_k).
```
Choose c>0 fixed small relative to the target mass. Then the derivative is bounded by 2πc; the measure with density T_*+F'_N is positive with fixed total mass, and its arc discrepancy is at least F_N(0)=c/N because F_N has zero mean. Its energy is a fixed constant times 1/(N² S_N). The hypothesized estimate therefore implies
```
√S_N ≪ (log N+log S_N) L(O(log N+log S_N)).
```
Doubling gives at most polynomial growth for L. If log S_N≥log N along arbitrarily large N, the left side would outgrow every polynomial in log S_N. Thus log S_N<log N eventually, and doubling implies S_N≪(log N)² L(log N)².

Now choose N_j=floor(exp(2^j)). The harmonic sum over N_(j−1)<k≤N_j is comparable to 2^j. Cauchy–Schwarz forces
```
Σ_(N_(j−1)<k≤N_j) w_k ≳ 1/L(2^j)².
```
The disjoint blocks and summability therefore require Σ_j 1/L(2^j)²<∞. For nondecreasing L this is equivalent to the stated integral criterion on successive dyadic t-intervals, completing the converse. These witnesses are smooth positive measures; the restriction comes from the single quadratic observation rather than a pathology of atoms.

## Arithmetic interface

Apply this kernel to the [dyadic log-circle of twin starts](https://github.com/eliottcassidy2000/abstract-structures/blob/fbb3869bcf3245ddfadaa2edbd8728ec645c7b5c/abstract-concepts/hardy-littlewood-dyadic-pair-pair-green-energy.md) with weight (log p)²/p and expected total 2C₂ log 2. The coefficient zero supplies squared mass error, and the rest is one bounded signed aggregate on parallel prime quadruples. Its diagonal tends to zero and does not hide a mass of coincident starts. The forward and reverse equivalence with the twin asymptotic follow by arc control and partial summation. The theorem prices recovery from this aggregate; proving the cancellation for actual twin primes is still open.
