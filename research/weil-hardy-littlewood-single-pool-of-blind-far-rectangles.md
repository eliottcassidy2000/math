# A single weighted pool of blind far-edge rectangles can force the twin main term

The [family theorem](https://github.com/eliottcassidy2000/math/blob/40c2af00d9176dfae921125c0ea65327296f81d2/research/hardy-littlewood-far-edge-rectangle-family-common-parity-clock.md) assumes a separate asymptotic for each rectangle. When the rectangles share their late interval, **one pooled asymptotic** is enough. In particular, two separately blind rectangles can be combined into one nonnegative scalar supported entirely on separations greater than (1−η)X for any fixed η>0. No arithmetic estimate for the pool is proved.

## One scalar, with a two-step certificate

Fix c>0 and integer m≥2. Take
```
H=4c,    K_1=(4m+1)c,    K_2=(8m−2)c,
β=e^(−H),    α_i=e^(−K_i).
```
Either rectangle with cutoffs (α_i,β) is individually blind: their reduced near-step integers are 4 and 2 respectively in the [commensurable parity criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/24e324d8cc4cecac964874a33bf33d91236b4beb/abstract-concepts/hardy-littlewood-commensurable-rectangle-delay-parity.md). But 2K_1=H+K_2, so two negative steps meet one positive and one negative step at exactly the same earlier address.

Let A count twin starts and s₂ their singular-series constant. Only require
```
[A(α_1X)/α_1 + A(α_2X)/α_2] [A(X)−A(βX)]
    ~ 2(1−β) s₂² X²/log⁴X.
```
This is a positively weighted sum of two four-prime counts, not two separate estimates. Choose c small enough that β>1−η/2, then m large enough that α_1<η/2 (α_2<α_1). Every retained separation is greater than (β−α_1)X>(1−η)X.

## Proof and complete discrete design rule

More generally let β=e^(−hc), α_i=e^(−k_i c) with integers k_i>h>0, and use positive rectangle multipliers λ_i of the form above or arbitrary. Their normalized far weights are q_i=λ_iα_i/Σ_j λ_jα_j. Let a(t)=A(e^t)t²/(s₂e^t), use the usual twin upper bound a≪1, and denote the relative pooled error by e(t). The pooled asymptotic or just small bounded error forces a bounded away from zero: the late block is positive, its normalized size is at least a fixed positive constant by the product and boundedness of the earlier factor, and it is at most a(t). Removing the fixed logarithmic dilation factors with o(1) error gives
```
a(t)=β a(t−hc)+(1−β)(1+e(t))/(Σ_i q_i a(t−k_i c))+o(1).
```
Write u=log a. At e=0 the log of the right-hand side is a strictly positive convex weighting of the signed inputs u(t−hc), −u(t−k_1c),… in its mean-value representation about zero: the coefficients are the integrated absolute derivatives, sum to one, and are uniformly bounded below on compact ranges. Indeed the derivative through the denominator is the normalized q-weighted exponential soft maximum times the fraction of the second summand. Small e introduces O(e) residual. Thus from a signed extremum, *all* children inherit the forced signed extreme, not merely the selected rectangle. For the explicit pair, the two-step opposite-sign collision immediately yields limsup|u|=O(limsup|e|), and if e→0 gives a→1.

In general let g=gcd(h,k_1,…,k_r). If h/g is even and every k_i/g is odd, u(t)=γ cos(πt/(gc)) passes the pooled test exactly at the normalized recurrence level, for any positive q_i. It yields a monotone synthetic integer count after small-amplitude scaling and rounding, not a prime counterexample. Otherwise there is an integer relation among the delays having an odd total coefficient on the negative steps. If none existed, assigning signs + to h and − to each k_i would descend to a character of the group gZ; its only nontrivial character to {±1} is precisely the excluded parity pattern. Splitting the relation between positive and negative coefficients produces two opposite-sign words at the same delay. This is the same design criterion as for the separately supplied common-near family, but now only a single sum is tested.

## Sharp first-order error for the pool

On the space of bounded profiles modulo errors vanishing at late times, with U the backward shift by c, the linearized identity is
```
D(U)u=(1−β)e+O(||u||²+||e||²),
D(z)=1−β z^h+(1−β)Σ_i q_i z^(k_i).
```
In the detectable case D has no roots in the closed unit disk. For |z|<1 the delayed terms have total magnitude less than one; at equality on the boundary the only possible zeros satisfy z^h=1 and z^(k_i)=−1 for all i, exactly the parity obstruction. The Taylor coefficients v_n of 1/D therefore decay exponentially. Since the collision already gives ||u||=O(ε), where ε=limsup|e|, the sharp first-order factor is
```
(1−β) Σ_n |v_n|.
```
For sharpness pick a smooth bounded periodic forcing with signs of the first N coefficients at the N+1 distinct sample points on a period longer than Nc. Apply the inverse, then scale to small amplitude; its derivative stays bounded and the underlying continuous count becomes increasing with increments below one per integer at late scales. Integer rounding is negligible. At the marked sample the finite signed sum attains its absolute norm up to the coefficient tail, and the nonlinear error is quadratic. This adapts the [positive forward-pool error calculation](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md), not its numerical inverse coefficients: the near branch now has a positive sign in the recurrence.

The [near-diagonal polylog block test](https://github.com/eliottcassidy2000/math/blob/10e0493228510af4852f2552e20665a35696b263/research/weil-hardy-littlewood-polylogarithmic-near-diagonal-blocks.md) avoids far separations instead. Both are sufficient arithmetic targets, with no implication between their actual-prime estimates established.

AI-assisted proof.
