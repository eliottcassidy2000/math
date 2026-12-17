# Mean error suffices in the polylogarithmic far-edge twin test

The [offset early-map pool](https://github.com/eliottcassidy2000/math/blob/c98220752ddb75f68af460e3db3d8779c72e4c4b/research/hardy-littlewood-polylogarithmic-far-edge-pool-by-offset-early-map.md) narrows the four-prime target to separations above X−O(log²X log log X) but stated a pointwise relative estimate. That hypothesis can be weakened to **mean absolute relative error on each sliding unit interval of log height**. No uniform short-interval twin asymptotic is required even for the pool. The actual mean error is still unproved.

Use the same functions as in the source: write t=log X, S(t)=t−e^(−t)t²log t, R(t)=log t and T(t)=R(R(t)−1/2). Let B(t)=A(e^t), W(t)=V(e^t), a(t)=B(t)/W(t). The late normalized count, early pool, and observed product are
```
D(t)=[B(t)−B(S(t))]/[W(t)−W(S(t))],
C(t)=[a(R(t))+a(T(t))]/2,       G(t)=C(t)D(t).
```
Under the ordinary upper-sieve bound, the sufficient arithmetic hypothesis is now
```
∫_(t−1)^t |G(s)−1| ds → 0.
```
The conclusion is A(X)∼V(X), hence the Hardy–Littlewood triangle deficit bound. The arithmetic windows themselves are unchanged.

## Turn shrinking intervals into a unit-log cumulative read

Write ℓ(s)=s−S(s). For an atom of B at log location r, its contribution to D(s) is supported on [r,S^(-1)(r)) up to endpoints. As r→∞, this interval has length (1+o(1))ℓ(r), and over it W(s)−W(S(s))=(1+o(1))ℓ(r)W'(r), uniformly on bounded translates of a large t. This follows directly from ℓ(s)=e^(−s)s²log s, S'(s)→1, and W'(s)=2C₂ e^s/s². In particular the atom's **full** integral against W'(s)D(s) is 1+o(1), and its full integral against D(s) is comparable to 1/W(r). There is no prime distribution assumption in this Fubini calculation.

The sieve upper bound gives C≤M eventually. Since the mean of G on a unit interval tends to one, the integral of D is bounded below. Every atom contributing to ∫_(t−1)^t D lies between t−2 and t, whence that integral is at most O(B(t)/W(t)). This gives a uniform positive floor for a at all large t, and therefore for C. It follows that D−1/C tends to zero in L¹ on every sliding unit interval.

In particular ∫_I D≤O(|I|)+o(1) on subintervals of length ≤1 with large starting point, uniformly in the subinterval. The full-atom calculation, enlarging I to the right by the negligible maximum ℓ there, now gives
```
|B(s+h)−B(s)|/W(s) ≤ O(h)+o(1)    (0≤h≤1),
```
uniformly as s→∞. Thus a is asymptotically equicontinuous on local log intervals. Applying the full-atom calculation on [t−1,t], with its two boundary strips controlled by this fact, gives
```
B(t)−B(t−1) = ∫_(t−1)^t W'(s)D(s) ds + o(W(t)).
```
Replace D by 1/C in the integral, since W'(s)/W(t) is bounded there. As R,T vary by o(1) on unit intervals and tend to infinity, asymptotic equicontinuity gives C(s)=C(t)+o(1) throughout the interval. We obtain the fixed-wait recurrence
```
a(t)=e^(−1) a(t−1)+(1−e^(−1))/C(t)+o(1).
```
The limit e^(−1) is just W(t−1)/W(t).

## Three ordered leaves force contraction

Set f=log a. On the compact range established above, take logarithms of the positive mixtures to express f(t) as a coefficient sum with signs +,−,− at t−1,R(t),T(t), up to o(1); the absolute coefficients sum to one and are bounded below. Keep the direct negative leaf at T(t)=R(R(t)−1/2). Unroll the negative R(t) leaf to get a positive double-R leaf at R(R(t)). Expand its still-negative unit-wait branch once more, giving a positive leaf at R(R(t)−1). Thus there are two positive leaves on opposite sides of the direct negative leaf, all at distances o(1) and with coefficients uniformly bounded below. To bound f from above pair the earlier positive leaf with the negative one, and for the lower bound pair the later leaf. Monotonicity of B bounds the appropriately ordered difference of f by O(the time gap), since (log W)' is bounded. Each pairing removes a fixed amount from the naive sum of absolute coefficients, paying o(1). Taking limsup |f| forces zero.

The [mean-power compact taper](https://github.com/eliottcassidy2000/abstract-structures/blob/a526f1b0306289c106b22104050e1728c01eea45/abstract-concepts/hardy-littlewood-compact-window-sharp-mean-power-inverse.md) also replaces uniform errors by sliding means, for a linear observation. Here the first step is instead a Stieltjes transport of the actual late-interval atoms. The [moving singular-series threshold](https://github.com/eliottcassidy2000/math/blob/a25c77b424784904239e9d234599cb801bc18f35/research/parallel-prime-shift-local-singular-series-uniform-threshold.md) addresses local sieve weights, not this four-prime mean; the [long-lag Chowla energy route](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) gives a separate arithmetic target. This establishes the implication, not the mean estimate on actual primes.
