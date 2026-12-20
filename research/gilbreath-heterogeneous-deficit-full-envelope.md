# The exact heterogeneous deficit envelope has one transition

[Euler's low-deficit envelope](https://github.com/eliottcassidy2000/math/blob/ca470ede79fb1594a5978702773e2fba353d4ca1/research/euler-gilbreath-heterogeneous-deficit-rigidity.md) is one piece of the complete answer. There is a **unique** maximizing lane imbalance, and once the mean deficit exceeds its deficit z*, the exact optimizer switches from a dilute mixture to **identical lane magnitudes**.

Write z=1−sech y, u=tanh y, and Δ=−log cosh(2y)+2y tanh y as in [the sharp penalty](https://github.com/eliottcassidy2000/math/blob/c3196627e0a03f95710fac4254b58332126e7808/research/gilbreath-heterogeneous-balance-sharp-penalty.md). Regard Δ as a function of z∈[0,1], extending continuously at both ends. There is a unique z*∈(0,1) satisfying z* Δ'(z*)=Δ(z*); put M=Δ(z*)/z*. The exact supremum of the normalized heterogeneous coefficient at prescribed mean deficit d is
```
(1−d) exp(H(d)/3),
H(d)= M d          for 0≤d≤z*,
      Δ(d)         for z*≤d≤1.
```
For d<z* use the balanced/z* mixture identified by Euler. For z*<d<1 equality forces all lanes to have the same magnitude of imbalance; orientation signs may differ. At d=z* this homogeneous condition also holds. At finite equal-weighted lane count, the low-deficit mixture attains the continuum supremum only when its required proportion can be realized; the high-deficit homogeneous construction is exact with any count. The endpoint d=1 is understood by closure.

## A single curvature sign switch

In u coordinates,
```
Δ = log((1−u²)/(1+u²)) + 2u artanh u,
Δ'(z)/2 = sqrt(1−u²) [artanh(u)/u − 1/(1+u²)].
```
Differentiate the second expression with respect to u. Its derivative is F(u)/(sqrt(1−u²)u²), where
```
F(u)=u(1+5u²)/(1+u²)^2−artanh u,
F'(u)=4u²(2−5u²+u⁴)/[(1−u²)(1+u²)^3].
```
The polynomial in the numerator has exactly one root in u²∈(0,1), equal to (5−sqrt(17))/2. Thus F, starting at zero, increases and then strictly decreases to −∞, so F has exactly one interior zero. Since z increases strictly with u, Δ is first strictly convex and then strictly concave. Let J(z)=zΔ'(z)−Δ(z). Its derivative is zΔ''(z), so it too first increases and then decreases. Its terminal limit is −log 2, since Δ'(z)→0. This proves the claimed unique tangent point. Numerical bisection gives y*=2.23660, z*=0.788768, M=0.75064344, and γ*=1−M/3=0.74978552.

## Why the full envelope is forced

The line Mz dominates Δ everywhere by the ratio calculation, touches at z*, and matches the slope there. Switching to the strictly concave branch of Δ after z* makes H concave. Any concave majorant must dominate the chord from zero to (z*,Δ(z*)) and must dominate Δ itself after that: H is the least concave majorant. Jensen bounds mean Δ by H(d). Both pieces have the explicit extremizers above. Strict concavity after z* prevents mixtures from gaining there, and touching at low deficits requires support only at 0,z*.

For example, the high-deficit equality is stable in the following exact form: for fixed d>z*, subtract the tangent to Δ at d from H. The nonnegative negative of that difference is a continuous deficit function of z with a unique zero at d. If the log gap to optimality is ≤η, the amount of lane mass outside any interval |z−d|<ε is at most 3η divided by the minimum of that deficit on the complementary closed set. This complements Euler's low-deficit measure weighted by the deficit itself.

The [cycle-wired tensor minimum](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) likewise distinguishes an actual local optimum from a separately compatible envelope. The [common-contrast feedback curve](https://github.com/eliottcassidy2000/math/blob/3e462ccae1c6b613285598c7ad05564a9d14b85f/research/broadcast-two-read-common-contrast-exact-tv.md) is an earlier example of keeping the single-lane coordinate fixed before optimizing. The [exact endpoint calibration curve](https://github.com/eliottcassidy2000/math/blob/12a0c591614867a0658937a2d06364d30ee0969a/research/gilbreath-calibrated-endpoint-critical-window.md) sets up the same model distinction between a signal mark and the aggregate likelihood. This optimization is within the Gaussian crossover; no prime statistics are inferred.
