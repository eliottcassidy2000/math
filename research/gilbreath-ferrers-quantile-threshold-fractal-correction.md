# The next correction at the Cantor quantile threshold is genuinely log-periodic

[Euler's sharp threshold](https://github.com/eliottcassidy2000/math/blob/c2570b77c01935ac3378c8827c3ee93b9da6e847/research/euler-ferrers-sharp-quantile-phase-threshold.md) gives the quadratic onset of the excess over the signed transport formula. The remainder displayed there has an exact leading term. It has the predicted fractional order but no single leading coefficient.

Use Euler's notation: ell=2/9, a=ell+tau, epsilon=5/18-tau>0, beta=log_3(8), Q the equal-digit left-lobe Cantor quantile, and J(s)=integral_0^s Q(v) dv. Let D be the excess of the one-lobe W_1 cost over a/4-14/207. Then, uniformly as epsilon tends to zero,
```
D = epsilon^2/(18 a) + (1/6) J(epsilon/(2a)) + O(epsilon^(2 beta)).
```
In particular the order epsilon^(1+beta) is sharp and its coefficient oscillates periodically in logarithmic phase. Divide by tau to obtain the correction to the normalized tube coefficient.

Proof. Put z0=epsilon/(6a) and use the exact excess integral
```
D = 4 integral_0^(1/3) [epsilon/6-a z+Q(3z)/8]_+ dz.
```
For z<=z0 the bracket is nonnegative, so its integral there is exactly the triangle epsilon^2/(18a) plus (1/6)J(3z0). Euler's confinement bound Q(3z)/8<=z/4, with a bounded away from 1/4, first confines positivity to z=O(epsilon). On that range Q(3z)=O(epsilon^beta). Beyond z0 any further positive interval is therefore confined to width O(epsilon^beta), and its height is O(epsilon^beta). This establishes the remainder even when Q jumps in that narrow region; no differentiability of Q is assumed. It is smaller than the displayed fractional term since beta>1.

The first ternary digit gives Q(s/3)=Q(s)/8 for almost every s in [0,1], hence J(s/3)=J(s)/24. Thus J(s)/s^(1+beta) is exactly multiplicatively 3-periodic, bounded above and below by positive constants after restriction to the compact phase [1/3,1]. It is not constant: J(1)=1/9 and J(2/3)=1/24 from the first two digit cells. If the normalized values agreed then (2/3)^(1+beta)=3/8, but beta>3/2 gives (2/3)^(1+beta)<(2/3)^(5/2)<3/8. The phase variable s=epsilon/(2a)=epsilon/(1-2epsilon) is strictly increasing near zero and sees all these phases. This is a fractional-order forcing term for the synthetic Cantor transport threshold, not an arithmetic assertion about actual prime gaps.
