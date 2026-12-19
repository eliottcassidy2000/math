# The first-fold lift bits under uniform entrances have exact correlations

Unlike uniform distinct outputs, uniform entrances weight each output by its [fiber size 2^K](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md). For the first right-edge fold at cap H≥2, take the old heights X_i independent uniform in {0,...,H}. The next output is Y_i=|X_i−Y_(i−1)|, and fold its position to R_i=min(Y_i,H−Y_i). Let I_i=1 when Y_i can be lifted in two ways.

Then the folded states follow a refresh chain with exact kernel
```
P(r,s) = (H*pi(s) + 1_{r=s})/(H+1),
pi(s) = #{a mod H : min(a,H−a)=s}/H.
```
In stationarity the mark mean is H/[2(H+1)] for even H and (H−1)/(2H) for odd H. At every positive lag the covariance is positive at caps 2–6 and negative at every cap ≥7; its magnitude decays by exactly 1/(H+1) per additional lag. As H grows, the nearest-neighbor covariance tends to −1/12 and the variance per step of the number of marks tends to 1/12, not the Bernoulli variance 1/4.

## Refresh and mark calculations

Modulo H the entrance X_i is uniform on the circle except that 0 has one extra copy. The folded absolute difference is circular distance: the uniform part of X_i refreshes to pi, and the extra copy sends the folded state back to r. This proves the kernel. A doubled lift requires ordinary (unfolded) difference a between 1 and r, with two entrance values for each a. In that case the next folded state is a. Therefore the forward mean given r is 2r/(H+1), while the joint contribution of a mark and a particular next folded state a is 2/(H+1) for each 1≤a≤r, irrespective of the previous unfolded orientation.

Write M=E_pi R, S=E_pi R², theta=1/(H+1), and mu=2M/(H+1). The previous rule gives
```
E[I_i I_(i+1)] = 2(S+M)/(H+1)^2,
gamma = Cov(I_i,I_(i+1)) = (2S+2M−4M²)/(H+1)^2.
Cov(I_i,I_(i+l)) = theta^(l−1) gamma, l≥1.
```
The last step follows by conditioning at R_i and refreshing for l−1 steps; every nonconstant mean contracts by theta. The exact limiting variance per step at each H is mu(1−mu)+2 gamma/(1−theta). The stationary calculation also gives the long-run variance rate from any fixed entrance carry: couple on the first refresh, which has a geometric tail, and then use the same joint transition on folded state and mark. Direct summation gives M=k/2, S=(2k²+1)/6 for H=2k, and M=k(k+1)/(2k+1), S=k(k+1)/3 for H=2k+1. This proves the sign claims and the limiting variance. At cap 7 the first-lag covariance is −1/196, the first negative cap in this sampling law.

The [uniform-output pressure](https://github.com/eliottcassidy2000/math/blob/43641904271ad260dd81d5b1329c9fc3cd276438/research/gilbreath-first-image-full-lift-pressure-uniform-law.md) is consistent with the limiting variance after the size-bias tilt, but the exact refresh law, finite-cap sign change and full lag dependence come from this separate circular-distance calculation. [Exact versus partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates uniform outputs from uniform lifts; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) preserves the joint mark and next state; [local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) exposes the one-state refresh. This is a synthetic first-fold calculation, not an actual prime model.
