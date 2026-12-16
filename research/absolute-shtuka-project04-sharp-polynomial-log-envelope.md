# Project 04: a sharp polynomial–logarithmic cutoff

For the five real inequalities in the [released P.M72190 interface](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M72190.lean), the [fixed-degree proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/21e938a2c410f8a0edc3a02560aea0257e9676f3/sources/project04-serre-wb-fixed-degree-uniform-two-scale-cutoff.md) gives the sharp bound
```
p <= C_* A^120 d^360 (log A)^240,
C_* = (10^30)^(α₀−120)/(30 log 10)^240,
```
where α₀ is the sharp real A-exponent at A=10^30,d=1. The worst pair is the same for this new normalization but that does not follow just by taking the maximum old exponent. At fixed d the normalized cutoff decreases with log A; at the least admissible A=10^30 d^7 the product α²W decreases along the degree frontier. This separates the actual degree and logarithmic powers from a pure A-power bound.

For fixed d, the leading A-exponent is 120. The value 1200/7 appears only when following the full degree frontier d=(A/10^30)^(1/7). The analytical companion gives a uniformly corrected Lambert inverse retaining the factor 1+1/(2d²); that factor is not a vanishing error when d stays fixed.

This is a real-valued interface statement, not a revised Lean file, a new estimate on the arithmetic inputs, or a global shtuka definition.
