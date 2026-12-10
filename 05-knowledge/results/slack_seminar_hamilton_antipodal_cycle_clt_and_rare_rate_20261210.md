# The antipodal two-layer cycle spectrum has a Gaussian bulk and an exact rare rate

December 10, 2026. Asymptotic consequences of [Shannon's full cycle-spectrum transfer](shannon_hamilton_near_antipodal_all_layer_cycle_spectrum_20261210.md) in the maximally antipodal odd case (inverse length (q−1)/2). Choose the two physical matchings independently and uniformly, then compose their two layers and the rotation. This is a model family, not an assertion about general Cayley cycles.

Let K_q be the number of cycles of the resulting permutation, φ=(1+sqrt(5))/2. Then
```
(K_q − q(3−sqrt(5))/10) / sqrt(q(6sqrt(5)−5)/125) ⇒ Normal(0,1),
P(K_q=1) ∼ (1/2) [(1+sqrt(2))/φ²]^q.
```
Conditioned on being Hamilton, each of the two matching occupancies is asymptotic to q/4 in probability, compared with (5−sqrt(5))q/10 before conditioning.

## Gaussian bulk from two binary occupancy chains

By Shannon the cycle count is 1+m plus a parity bit, where m counts transitions A→B. Due to the individual matching constraints, such a transition at i is precisely first-layer occupancy at i and second-layer occupancy at i+1 (the other two neighboring occupancy bits are then zero). Thus it is the product of two independent shifted hard-core processes. The infinite-volume single-layer chain on {0,1} is the Perron chain of [[1,1],[1,0]]; its occupied density is d=(5−sqrt(5))/10, and its nontrivial eigenvalue is r=−φ^(−2). Its occupancy covariance at separation k is d(1−d)r^k. This gives mean d² per transition and, for k>=1, covariance of the product observables
```
2d³(1−d) r^k + d²(1−d)^2 r^(2k).
```
Add the lag-zero variance d²(1−d²) and twice the summed covariances to obtain (6sqrt(5)−5)/125. The corresponding cyclic finite model has the same asymptotic variance: the positive Perron chain has exponentially decaying errors away from the closing bond, or one can differentiate the simple root of the marked transfer at z=1. In detail, the mgf of m is tr(T(e^t)^q)/tr(T(1)^q) with Shannon's 4×4 transfer. It is primitive near t=0, so analytic perturbation and Taylor expansion at t/sqrt(q) give the Gaussian limit for the cyclic experiment. The parity correction is bounded and vanishes in the limit.

## The unlikely Hamilton sector

At a=b=1 let v mark A→B transitions in the transfer. Its characteristic polynomial is
```
λ^4−λ³−(v+3)λ²−λ+v.
```
The unrestricted total count is asymptotic to φ^(2q), since it is the square of the number of cycle matchings. The Hamilton count is the even-degree projection of tr(T(0)^q) with both layer marks set to 1. The unsigned transfer at v=0 has Perron root 1+sqrt(2), from λ(λ+1)(λ²−2λ−1). The sign-weighted transfer (both layer weights −1) has strictly smaller spectral radius: its entrywise absolute values equal the primitive unsigned matrix, and equality in the Perron triangle inequality would force its signs to be a common scalar times a diagonal gauge. The positive loop at the empty state forces that scalar to be 1, while the two-step empty→A→empty cycle is negative, a contradiction. Thus the even projection divides the leading trace term by exactly two. This yields the asserted rare probability and an exponentially smaller relative correction.

Retain the two weights a,b near one in the unsigned v=0 transfer. Its nonzero Perron root satisfies
```
λ³−λ²−(a+b+ab)λ−ab=0.
```
The signed branch remains uniformly smaller in a neighborhood. Differentiate log λ with respect to log a or log b at one. The resulting derivative is (2λ+1)/(4λ²)=1/4 at λ=1+sqrt(2); exponential Markov estimates, or the second derivative and Chebyshev, give the conditional law of large numbers for both occupancies. Thus conditioning on one cycle makes the controlling forbidden adjacent event disappear and reduces each layer density, with the exact tilted Perron branch giving both effects.
