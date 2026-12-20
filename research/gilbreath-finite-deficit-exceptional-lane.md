# The exceptional finite-deficit lane is real

[Euler's finite-bank reduction](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md) leaves at most one smaller positive lane, while [the diverging-total law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) removes it when the total deficit grows. At bounded total deficit it cannot always be removed: **for D just above one, every optimizer has two different positive lanes, both interior**. This holds in every bank of at least two lanes.

Write c for the unique inflection point of Δ proved [here](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md). In fact c>1/2: its curvature sign at z=1/2 is positive since
```
F(√3/2)=38√3/49−log(2+√3)>0.
```
Also
```
2Δ(1/2)=2[√3 log(2+√3)−log 7] < log 2 = Δ(1).
```
For instance these strict inequalities follow from 1.73205<√3<1.73206, 1.31695<log(2+√3)<1.31697, 1.94590<log 7 and 0.69314<log 2 (obtainable by the convergent atanh series for the logarithm). Thus for all sufficiently small ε>0, with D=1+ε, we have D<2c, D/2<z*, and 2Δ(D/2)<Δ(1).

Every equal-active candidate must use at least two lanes. Since Δ(z)/z is increasing up to the unique tangent point z*, its total gain is at most D · [Δ(D/2)/(D/2)]=2Δ(D/2). The trial (1,ε) already gives strictly more than Δ(1). It cannot be an optimizer: transferring a sufficiently small deficit from the saturated lane to the other increases gain because Δ'(1)=0 and Δ'(ε)>0. Euler's reduction and D<2c now force exactly one larger interior lane and exactly one smaller positive lane; no equal-active candidate attains the optimum.

## The branch peeling off the saturated lane

There is a local optimizing branch near the trial (1,ε), with deficits 1−v and ε+v. As ε↓0 it satisfies
```
v ∼ 8ε/[3 log(1/ε)],
gain above the saturated trial ∼ 64ε²/[9 log(1/ε)].
```
To prove this, the derivative formula in the continuum envelope gives Δ'(z)=(16/3)z+O(z²) at zero and Δ'(1−v)=2v(log(2/v)−1/2)+O(v³ log(1/v)) at the other end. The derivative of Δ(1−v)+Δ(ε+v) is positive at v=0 and negative at v=C ε/log(1/ε) for any fixed C>8/3 and all sufficiently small ε. It is strictly decreasing on this interval, because Δ''(1−v) tends to −∞ while Δ''(ε+v) stays bounded. The unique zero there gives the first equivalent. Integrating the two derivative terms yields (16/3) ε v−v² log(1/v)+o(ε²/log(1/ε)), giving the stated gain. This local branch statement does not assert uniqueness or identify which interior pair globally maximizes over all possible splits.

The exception is a different phenomenon from [finite rounding near the continuum tangent](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). It is caused by a saturating lane's vanishing marginal cost, not a cubic rounding bias. There is an analogous capacity boundary in [the floor-constrained two-read bank](https://github.com/eliottcassidy2000/math/blob/9a5c58936e47e86b0b39523593e5fb628db465bd/research/hadamard-broadcast-noise-floor-matched-star-tv-local-envelope.md), and a similar distinction between a category total and its named realization in [Camion–Busch overlap counts](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md). This is a finite optimization of the Gaussian crossover coefficient, not finite prime data.
