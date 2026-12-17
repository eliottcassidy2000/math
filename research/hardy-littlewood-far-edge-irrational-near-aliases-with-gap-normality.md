# Irrational far-edge tests have quantitatively near-invisible oscillations

The [far-edge classification](https://github.com/eliottcassidy2000/math/blob/8fbc9a8c5c4e3f86720d0d176e3f8cb0e5b49e2c/research/hardy-littlewood-far-edge-rectangle-exact-delay-ratio-classification.md) says one irrational ratio of log delays suffices qualitatively. Quantitatively, **no irrational cut has a count-error bound with exponent greater than 1/3 in general**. The single-phase-lock calculation gives the simpler square-root obstruction; the following frequency adjustment is stronger. For suitable irrational cuts there is no positive power bound at all. The examples can be realized as twin counts of synthetic integer sequences passing [Fermat's growing wheel, fixed-order residue laws, and gap-moment tests](https://github.com/eliottcassidy2000/math/blob/4f5f64ed94b32db29d0a10758a9706f02f1436b8/research/fermat-hardy-littlewood-gap-moments-residue-normality-twin-rate-separation.md), not merely as abstract monotone counters. They are not examples involving actual primes.

## Lock one term and almost flip the other

Write τ=−log β, σ=−log α and θ=σ/τ. Let a(t) denote the normalized cumulative twin count at X=e^t. The normalized rectangle discrepancy, up to an o(1) normalization error as t→∞, is
```
F(t)= a(t−σ)[a(t)−β a(t−τ)]/(1−β)−1.
```
For a positive integer n choose ω=2πn/τ and set u(t)=r cos(ωt), a(t)=exp(u(t)), where r=1/(2ω). Then the positive delay is locked exactly: a(t−τ)=a(t). The **nonlinear** residual is simply exp(u(t−σ)+u(t))−1, so its supremum is
```
ε_n = exp(2r sin(πδ_n)) − 1,
δ_n = distance(nθ, 1/2 + Z).
```
The count error is exp(r)−1, of order 1/n, while ε_n is of order δ_n/n at a close return. The target count T(X)=s₂X exp(u(log X))/log²X is eventually strictly increasing: its logarithmic derivative in t is 1−2/t+u′(t) and |u′|≤1/2. Moreover T′(X)=O(1/log²X), so its integer crossings are widely separated.

For any irrational θ there are infinitely many n with δ_n≪1/n. Indeed for arbitrarily large coprime approximants p/q with |θ−p/q|≤1/q², the residues np/q, 1≤n≤q, enumerate the q-point grid. One is within 1/(2q) of the half-turn, and replacing p/q by θ moves it by at most 1/q. Along an unbounded sequence of q the resulting n go to infinity, since no fixed n hits the half-turn exactly. This gives ε_n≪1/n², so a uniform estimate O(ε^γ) for any γ>1/2 is impossible at that fixed irrational cut. This is a lower obstruction, not a square-root upper bound.

Choose instead θ=K+Σ_j 2^(−N_j), with integer K≥2 and exponents N_j increasing so rapidly that N_(j+1)/N_j→∞. The j-th partial sum has odd numerator over 2^N_j. At n_j=2^(N_j−1), δ_(n_j) decays faster than every fixed power of 1/n_j. Hence ε_(n_j) does too, while count error is still of order 1/n_j. No fixed positive Hölder exponent can hold on this irrational cut. Choosing K large and β close to one places such an example within any prescribed far-edge separation band. In contrast an odd-denominator rational cut has the linear bound from the exact finite signed return in the classification.

## The cubic obstruction also survives implantation

[Euler's retuned near-resonance](https://github.com/eliottcassidy2000/abstract-structures/blob/9c183a9adb0b16eff17688cc7351e75cbc219256/abstract-concepts/irrational-far-edge-rectangle-cubic-noise-obstruction.md) cancels the first-order phase errors by adjusting the frequency by O(δ_n). It improves the residual to O(δ_n²/n), with count error still of order 1/n. That cosine also has uniformly small amplitude times frequency, so it meets the derivative conditions for the implantation below. Hence no exponent greater than 1/3 holds even within the synthetic integer models preserving the growing wheel and all the fixed-order gap and residue statistics. There is no matching upper stability claim.

## Realize the oscillating count while retaining the local tests

Keep Fermat's regular de Bruijn background and its disjoint adjacent pairs. Let X_j be the position at which the increasing target T first crosses integer level j. Match each late X_j to the first eligible background-pair midpoint at or after it, avoiding the same dyadic end guards as Fermat. The longest wait between eligible midpoints near X is O(log X · log m), where m is the slow alphabet parameter in the background. This remains true across a block seam since its omitted margins have this order. Distinct X_j are separated by Ω(log²X), so their assigned pairs are distinct and noninterfering.

At each assigned midpoint make Fermat's isolated CRT replacement v,v+2, keeping both sites in the current wheel's units. The displacement between X_j and its twin start is O(log X · log m), which is o(log²X). Consequently at any X at most a bounded number of target crossings can be on the wrong side of X, and the resulting twin count equals T(X)+O(1). This changes neither limiting residual above nor the lower bound on normalized count error.

The replacement rate remains O(1/log X) of all sites, and the same O(log m) bound on normalized gaps holds near the edited sites. Hence the fixed tuple laws, every fixed gap moment, the prime-count model in fixed progressions, and the growing wheel survive exactly as in the constant-rate proof. Between edits there are Ω(log X/log m) unmodified index sites, longer than the background's O(√log X) dyadic period, so the growing all-even parity blocks can also be retained. The construction supplies a different synthetic sequence for each n (or for each increasingly accurate test of stability); it does not contradict qualitative identification when one fixed sequence has ε=0.

The [prime-ending flow atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) cautions that a clock identity must preserve the underlying count marks. Three archive mechanisms: [irrational switch-phase corrections](https://github.com/eliottcassidy2000/math/commit/9e60f8df3d76607857e35abc69e842433dfb58aa) keep an almost-resonant phase even where the leading limit is fixed; [Pythagorean midpoint filters](https://github.com/eliottcassidy2000/math/commit/353fae5cad9e12b77945b202f7248d8c2212f3c2) motivate using a pinned midpoint rather than an unmarked neighborhood; [log-hazard smoothing](https://github.com/eliottcassidy2000/math/commit/22a27f3a282ffafaebab411701f1ed9343112605) distinguishes preserving aggregate laws from recovering their microscopic alignment. The real four-prime rectangle estimate is still open.
