# Rational resonance in the named two-prime drift shell

The [power-saving thin-shell law](gilbreath-shrinking-primorial-shell-power-saving.md) controls all cutoffs for fixed support. In the two-prime case there is a different, sharp picture at selected cutoffs: total counts work down to the mean spacing, while the *named exponent shares* can still be strongly biased. Here we resolve the full crossover: even a *uniform* share histogram can hide exact dependence on depth. Compare the [unmarked critical-scale count](riemann-gilbreath-two-prime-shell-critical-scale-rotation.md) and the [marked clustering criterion](gilbreath-two-prime-mesoscopic-shell-marked-clustering.md). This is a statement about admissible wheel phases, not about consecutive primes or Gilbreath's leading wall.

Let the heights be `c p^n s^m` with fixed c>0, different primes p,s, and n,m≥1. Write `a=log p, b=log s, α=a/b`. Let `P_i/q_i` be a continued-fraction convergent of α, and put `q=q_i, r=q_(i−1), δ=|rα−P_(i−1)|, ε=|qα−P_i|`. Use the cutoff `T=log c+a q+b`. In the half-open logarithmic band `(T−b,T]` each n=1,...,q contributes exactly one point, and no larger n contributes: the required m is the integer part of `(T−log c−a n)/b`. The scaled depths in this band are exactly the fractional parts of `(q−n)α`.

## Why abundance does not give the named exponent law

After the same grid replacement, the labels in successive grid positions advance by `±r mod q`, since `P_i r−P_(i−1)q=±1`. For an interval containing J grid positions, the actual sample differs from those J labels by only O(1) at the two ends. Hence its n/q register is, up to that bounded change of sample, a *second rotation*: J successive steps of `±r/q`. The named share `a n/T` differs from n/q by O(1/q).

## Exact crossover: rational bands and cancelling marginals

Orient the normalized share circle (replace n/q by −n/q and translate if needed) so that successive grid positions give the step `ρ=r/q`. Order the J points of the interval from its left edge and normalize depth to that interval, so the j-th grid point has depth `j/J+O(1/J)`. For bounded Lipschitz test functions, the empirical joint law of depth and oriented share differs by O(1/J) from the law on
```
(j/J, {x_0+jρ}),    0 ≤ j < J.
```
Here endpoints change O(1) labels and each retained depth moves by O(1/J); the share scaling error is O(1/q). This also applies when the widths are chosen to contain J exact grid sites.

Suppose J→∞ along selected cutoffs and for a fixed reduced rational u/v,
```
ρ→u/v,     J(ρ−u/v)→λ finite,     x_0→x on the circle.
```
Write j=v a+d. Each d gives a Riemann sum with weight 1/v. The limiting joint law is
```
U ~ Uniform[0,1],   D ~ Uniform{0,…,v−1}, independently,
Y = {x + uD/v + λU}.
```
Thus the conditional share is always supported on exactly v moving points, even when the marginal share is *perfectly uniform*. For k not a multiple of v the kth marginal Fourier coefficient vanishes; for k divisible by v it is `exp(2πikx)·integral_0^1 exp(2πikλt)dt`. It follows that the marginal is uniform **iff vλ is a nonzero integer**. At those resonances the Fourier coefficient at frequency v with a compensating depth test is exactly `E[exp(2πiv(Y−λU))]=exp(2πivx)`, of modulus one, whereas the independent law gives zero. This is an example where neither histogram detects the dependence.

Away from resonances, a practical sufficient condition for the independent uniform joint law is `J ||kρ||→∞` for every fixed nonzero integer k. To see joint (not merely marginal) convergence, approximate the depth test by step functions; on each consecutive block the geometric sum is bounded by `1/||kρ||`. The condition is also necessary for joint convergence: if J||kρ|| remains bounded on a subsequence, pass to a further subsequence with signed J(kρ−nearest integer)→t and initial phase convergent. The limiting kth moment against the continuous depth test exp(−2πit U) then has modulus one. This is an exact joint criterion on the finite inverse rotations, and does not assume anything about unbounded partial quotients of a given prime log ratio.

The marginal-histogram cancellation can occur whenever a fixed oriented prime log ratio has unbounded digits along a subsequence: then ρ→0 along that subsequence and choosing `J=round(1/ρ)` gives u/v=0/1 and λ=1. Here J→∞, J/q=O(1/r)→0, so the shell shrinks, the count grows, and both marginals are uniform, but the scaled depth predicts the oriented share modulo one. This is conditional for a specific prime pair; no such unboundedness is claimed.

## Certified finite check

For a finite example take p=5,s=3. Consecutive denominators are 5,699,123,737; 99,442,652,099; 204,584,427,935. At the middle cutoff, `q_(i+1)>2q`, so the grid error is strictly below half a grid spacing. Choosing boundaries halfway between grid sites gives actual windows of eight consecutive grid slots with exactly eight points and all their named n/q labels in a circular arc of length `7r/q<0.402` (up to the O(1/q) share scaling if a n/T is used). These denominators can be reproduced without floating-point decisions: at scale 10^95, sum the termwise floors of `2·10^95 z^(2j+1)/(2j+1)` for 0≤j<420 and z=(p−1)/(p+1), likewise for s. Each scaled log is between that sum and the sum plus 421, since the geometric tail at z≤2/3 is below one scaled unit. Run Euclid on both endpoints of the ratio interval; they agree through the three displayed denominators.

