# The fair near-balance prefactor genuinely oscillates

The [fair-word log-phase formula](https://github.com/eliottcassidy2000/abstract-structures/blob/b263e7d52b3fff56f4decd9bb2c76f199d94b8ff/abstract-concepts/erdos-dyadic-seam-near-balance-log-phase-profile.md) has a nonconstant periodic prefactor. No simulation is needed: one marked three-letter cylinder concentrates too much stationary mass for the pure power law to hold.

Let r=2/3 and let T be the stationary first ratio after a forced B. The phase profile and exponent are
```
H(v) = (1/4) Σ_(j∈Z) 2^(−j) Pr(T≤v r^(−j)),
α = log 2/log(3/2).
```
To prove H(v)/v^α nonconstant, it suffices to rule out Lipschitz continuity of H near one positive v. All terms in the sum move in the same direction, so H(b)−H(a) is at least Pr(a<T≤b)/4.

## The exact three-letter cylinder

For t=u/v and s=w/v, A sends (t,s) to (2t/3,1/6) and B to (1/[4(t+s)],t/(t+s)). Starting on the line s=1/6, a BBA block returns to it and its first coordinate becomes
```
f(t) = (2/3)(t+1/6)/(1+4t),    f'(t) = (2/9)/(1+4t)^2.
```
The ratio interval [0,3/2] is mapped into [1/9,10/63]. In this smaller interval f'≤18/169<1/8. The positive fixed point is t*=(√153−3)/72. In the stationary fair-letter construction, the event that the last 3k letters are (BBA)^k has probability 8^(−k). Its first block ends with A and places the state on the line s=1/6 inside the original ratio interval. The second enters the smaller interval, and each further block contracts about t* by at most 18/169. Thus on the event the forced-B first coordinate lies in a fixed-constant multiple of (18/169)^(k−2) around
```
v* = 1/[4(t*+1/6)].
```
The map from t to this forced-B coordinate is Lipschitz on the smaller interval. The corresponding intervals for T have mass at least 8^(−k), while their lengths shrink strictly faster. If desired, move the interval endpoints out by at most their length to avoid the countable set of excluded continuity phases. The j=0 increment of H alone rules out any finite Lipschitz bound at v*. Hence H(v)/v^α is not constant even when tested only at continuity phases. Moreover H cannot satisfy a pointwise Hölder bound there with exponent greater than log(8)/log(169/18).

This uses three separately retained pieces of information: the reset at A and terminal switch from the [microscopic address dictionary](https://github.com/eliottcassidy2000/math/blob/19473fc1866d4464aa425c9a1c7a4c46b085c337/research/weil-erdos-balanced-seam-marked-microscopic-defect-spectrum.md), the exact fixed block rather than its marginal letter count, and the positive increments of the [stationary logarithmic renewal profile](https://github.com/eliottcassidy2000/abstract-structures/blob/b263e7d52b3fff56f4decd9bb2c76f199d94b8ff/abstract-concepts/erdos-dyadic-seam-near-balance-log-phase-profile.md). The [actual carry-weighted exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/fb5aa50e10a725e93e80896753515d2363bf1e39/abstract-concepts/erdos-dyadic-near-balance-under-carry-mass.md) is a different sampling law: the cylinder probability there is not 8^(−k).
