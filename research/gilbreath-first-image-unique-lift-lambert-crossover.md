# The crossover from unique lifts to rare doubled steps

The [marked first-image transfer](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md) weights a distinct output by w^K, where K counts positions with two lifts. This note fills the shrinking-tilt range between the [unique-lift endpoint and fixed positive tilts](https://github.com/eliottcassidy2000/math/blob/527a6396d1f6bcf8451e95db0b4e27d7096454db/research/hardy-gilbreath-lift-pressure-joint-limit-zero-tilt.md). It is a synthetic first-image result, not a prime cooling estimate.

Let λ_H(w) be the Perron root and L=W(H), meaning L exp(L)=H. Uniformly for 0≤w≤1/2 as H grows, with w log(3/w) interpreted as zero at w=0,
```
H/λ_H(w) = W(H exp(Hw/2)) − Hw/2
           + O(w log(3/w) + L²/H).
```
In particular for w=2cL/H, uniformly for c in a fixed compact subset of [0,∞), write A=log(1+c). Then
```
H/λ_H(w) = L − A + A/((1+c)L) + O(L^(-2)),
log(λ_H(w)/λ_H(0))
 = A/L + [A²/2 − A/(1+c)]/L² + O(L^(-3)).
```
Thus the transition away from unique lifts is at a weight of order log H/H, not at a fixed small positive weight.

## Reduction of the exact root equation

Put λ=λ_H(w), u=H/λ, and R=(λ−1)/(λ+1−w). Summing the finite geometric series in the marked row equation gives, exactly,
```
even H: R^(H/2)     = (λw+2−2w)/(2λ−w)
odd H:  R^((H+1)/2) = (λw+2−2w)/(2(λ+1−w)).
```
Monotonicity and the unique-root estimate give λ≥λ_H(0) and u=O(L). For w>0 the right sides are bounded below by a fixed multiple of w. Also −log R≥1/λ for the indicated weight range and sufficiently large H, hence u=O(log(3/w)). Expanding the log on the left, and the rational expression on the right relatively to w/2+u/H, gives
```
u + log(u+Hw/2) = log H + O(w log(3/w)+L²/H).
```
Indeed the exponent on the left differs from −u by O(wu + H/λ² + 1/λ), and relative correction to the positive right side is O(w+1/λ). The derivative of the displayed left-hand function is at least one. Its exact solution is W(H exp(Hw/2))−Hw/2, proving the uniform estimate.

In the crossover put u=L+δ and divide e^(−u)=w/2+u/H, within the above relative error, by e^(−L)=L/H. This gives e^(−δ)=1+c+δ/L up to O(L²/H). Monotonicity bounds δ on compact c ranges, and expansion gives δ=−A+A/((1+c)L)+O(L^(-2)). The endpoint error at c=0 is O(L²/H), so taking the log of the root ratio gives the stated second coefficient. For example, at H=1,048,576 and c=1 the exact value of H/λ−L is −0.66355, already approaching −log 2 and consistent with the sign of the correction.

## Finite words

Let Z_{H,b}(n,w) be the weighted count from any entrance height b. The right Perron vector is geometric in the reflected height classes with common ratio R; its distortion has logarithm O(L) throughout the crossover, including w=0. Hence log Z = n log λ + O(L), uniformly in the entrance. If n/L²→∞ then
```
(L/n) log[Z_{H,b}(n,2cL/H)/Z_{H,b}(n,0)] → log(1+c).
```
For c>0, weighting outputs with (2cL/H)^K gives the limiting scaled log moment function log(1+c exp(s))−log(1+c): replace c by c exp(s) in the ratio and subtract its value at c. In particular LK/n converges in probability to c/(1+c) under this rare-lift tilt, by the elementary upper and lower exponential bounds near s=0. No independence of the lift marks is asserted. These estimates describe a finite-word pressure under a non-prime sampling law.
