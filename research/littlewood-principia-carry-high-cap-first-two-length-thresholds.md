# The first two exact high-cap length thresholds for critical carries

Complementing [Lagrange's quadratic proportional-cap regime](https://github.com/eliottcassidy2000/math/blob/f24e0eae1c90ae690eee7ceac469779cb4114755/research/lagrange-principia-mesoscopic-cap-crossover.md), let the digit cap be large enough that the length approaches the algebraic minimum. Here b=17^r, a=64/81, and an unrestricted integer carry word has y_0=b, y_L=0, e_j=81y_j−64y_(j+1), and r vanishing Hasse marks on its digit polynomial E. This varies the digit cap in the signed carry model; it does not assert realizability in a pinned phase.

Write K=81^(r+1) and C_j=binom(r,j), with zero beyond 0,...,r. Then the exact smallest caps to allow length at most r+1 and r+2, respectively, are
```
D1 = K C_floor(r/2);
D2 = min_{t in {floor(K/145),ceil(K/145)}} max_{0<=j<=r+1}
          |(K−64t) C_j −81t C_(j−1)|.
```
The ratio D2/D1 is asymptotic to [2 exp(−1/2)/(1+a)] / sqrt(r). Thus a *single extra slot* saves a square-root factor in the necessary digit cap.

## Exact endpoint and integer lattice

The weighted boundary is E(a)=81b, and the marks say E(z)=(1−z)^r Q(z), with Q integral. Thus Q(a)=K. There is no solution shorter than r+1. At length r+1 only the constant quotient K is possible. At length r+2, Q=A+Bz, and 81A+64B=81K gives A=K−64t, B=81t, t integral. Conversely for either such E, zE(z)−64b vanishes at a, so is divisible in Z[z] by the primitive linear polynomial 81z−64. The integer quotient gives the carry polynomial with constant b and the terminal zero, and the displayed coefficient heights are exactly the required caps.

## Why only the floor and ceiling matter

Reflect j to r+1−j. Their coefficient magnitudes are the absolute values of A C_j−B C_(j−1) and A C_(j−1)−B C_j. Their maximum is
```
|s| |C_j−C_(j−1)| + |d|(C_j+C_(j−1)),   s=(A+B)/2, d=(A−B)/2.
```
Here s=K/(1+a)−[(1−a)/(1+a)]d. The reverse triangle inequality shows that each pair is minimized at d=0, because C_j+C_(j−1)>=|C_j−C_(j−1)| and (1−a)/(1+a)<1. The maximum of the pair costs is convex in t, with real minimizer t=K/145. A convex function with that minimizer is nonincreasing to its left and nondecreasing to its right. This proves the claimed integer recipe. Rounding t costs at most 145·max C_j relative to the relaxed minimum (indeed at most half that), negligible on the scale of D2.

For the asymptotic put n=r+1. The largest absolute adjacent difference is the largest positive (n−2j)binom(n,j)/n on j<n/2, by reflection. The ratio of successive positive differences is at least 1 exactly when k=n−2j obeys k²−2k−n>=0. Thus its optimizing k is sqrt(n)+O(1). Stirling there gives
```
max |C_j−C_(j−1)| ~ 2^r / r · 2 sqrt(2/π) exp(−1/2).
```
Compare to C_floor(r/2)~2^r sqrt(2/(πr)) to get the ratio.

Three older mechanisms: [the central Pascal support's translated complement](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md) suggests pairing reflected addresses before comparing Pascal weights; [unequal two-tap affine Fibonacci lanes](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/gauss-two-tap-affine-center-sharp-fibonacci-lane-bound.md) distinguish free tap weights from the actual realizable discrete parameter; and [the multiplicity-weighted even-graph spectrum](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/01-canon/theorems/THM-4078-even-graph-triangle-quotient-spectrum-and-boolean-noncommutation.md) suggests preserving coefficient multiplicity rather than Booleanizing support. Here support alone would lose the square-root saving.
