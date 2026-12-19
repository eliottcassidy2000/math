# Exact square-root regret for the reciprocal clock

The [closed feedback value](./absolute-shtuka-ordered-bin-tail-closed-form-reciprocal-clock.md) gives the minimizing step, while the [constant-odds calculation](./absolute-shtuka-ordered-bin-clock-constant-odds-and-integrality.md) counts the exact finite denominators. The limiting policy also has a separate, exact perturbation cost.

At state α in (0,1], put u=√α/(1+√α), t=√p for a proposed next fraction p, and c=1/α−1. The Bellman regret factors as
```
p²/α+(1−p)³F(p)−F(α)
 = (t−u)² [1−2u/3+(8/3+2cu)t+ct²].
```
Indeed the objective is 1/3−2t²+(8/3)t³+ct⁴, with derivative zero at u and cu²+2u=1. Subtract its value at u and divide by (t−u)². The bracket is at least 2/3, since c≥0 and 0<u≤1/2. If t≤C√α, it is at most 1+(8/3)C+2C+C². Thus locally comparable square-root steps have a uniform quadratic cost even near the thin endpoint.

For any finite path with positive interior fractions let α_(i+1)=p_i and W_(i+1)=W_i(1−p_i)³, W_0=1. Its excess over F(α_0), with final payoff H, is exactly the sum of the displayed stage regrets weighted by W_i plus W_n(H−F(α_n)); this follows by telescoping the F terms. For H=1/3 all contributions are nonnegative. This prices rounding in the limiting control problem. The physical finite-bin denominators and exact stopping charge must still be tracked separately.
