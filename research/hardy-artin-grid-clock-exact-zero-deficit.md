# Exact root deficit of a positive grid clock

The [multiscale positive-clock budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) bounds the total integrated logarithmic rejection by mean time. On a finite grid there is an exact deficit, and the usual zero-reflection route to eliminating it may require **negative clock weights**.

Let P(z)=sum_j p_j z^j, p_j≥0, sum p_j=1, and F(v)=P(exp(iv/M)). If a ranges over roots of P strictly inside the unit disk with multiplicity, then
```
(1/pi) integral_R [-log |F(v)|]/v² dv
  = E[X] − (1/M) sum_a (1−|a|²)/|1−a|²,       X=j/M with probability p_j.
```
In particular the mean budget is exact iff the grid polynomial has no interior root, including no root at zero. Roots on the unit circle cost no deficit. For the single clock with weights (1−p,p), the left side is min(p,1−p)/M, not p/M when p>1/2. Independent convolutions add the exact budget; each uniform increment polynomial has only unit-circle roots and attains equality.

## Proof of the identity

On the disk factor P into a product of the finite Blaschke factors for its interior roots and a polynomial with no interior roots (multiply each reflected factor by a constant phase so that the new polynomial has value one at z=1). The factors have modulus one on the boundary. For r in (0,1) the logarithm of the modulus of the remaining polynomial equals the Poisson average of its boundary log modulus; this holds termwise for each polynomial root, including a unit-circle root by the integrable-log limit. With r=exp(−y/M), its radial derivative at the boundary contributes the original E[X] minus the interior-root derivative, which for (z−a)/(1−conj(a)z) is (1−|a|²)/(M|1−a|²). On the average side, dividing the disk Poisson kernel by y and sending y→0 gives csc²(theta/2)/(2M). The log modulus vanishes quadratically at zero, is smooth there, and has only integrable logarithmic singularities elsewhere, so dominated convergence applies. Finally periodize v^(-2) using sum_k (v+2 pi M k)^(-2)=csc²(v/(2M))/(4M²) to obtain the displayed constant. This is the zero-frequency [all-pass delay contribution](https://ocw.mit.edu/courses/6-341-discrete-time-signal-processing-fall-2005/aa0fbb84ec39521a7a44e481c7ce0d7c_lec03.pdf) translated into the positive probability-clock convention.

## A sharp positivity obstruction at width four

Take M=1 and the probability weights (4,0,1,9,4)/18. Before normalization its polynomial is proportional to
```
(z² − 3z/4 + 1/2)(z+1)(z+2).
```
The nonreal pair lies inside the disk, the root −1 lies on it, and −2 lies outside. By taking P(z)P(1/z), every real polynomial with the same magnitude on the circle and with support in nonnegative grid times is obtained by independently allocating the conjugate pair and the real root across reciprocal positions, possibly with a nonnegative integer time translation. The unit root is forced, and normalization at one fixes scale. The four candidates (before any shift) have coefficient lists with denominator 18:
```
original              (4,0,1,9,4)
reverse               (4,9,1,0,4)
no interior roots     (8,6,−1,3,2)
other reflection      (2,3,−1,6,8)
```
This list can also be checked by direct multiplication of each polynomial by its reversed coefficient polynomial. Only the first two are positive clocks. The best mean among them is **3/2**, whereas the zero-free spectral factor and the integrated rejection have mean/budget **7/6**. Thus exact magnitude forces a mean deficit of at least **1/3** under positivity, despite reflection preserving every frequency response magnitude. Shifting the grid only adds time and cannot fix negative coefficients. Tensor convolutions still add their budgets, but the example does not assert the same deficit for arbitrary higher-dimensional or continuous laws, or for changing the magnitude itself.

The transfer is exact: the clock's rejection measure sees the minimum-phase polynomial, while the admissible clock must keep positive weights and the original addition-grid interpretation. This does not establish Artin holomorphy, GRH, or global shtuka descent.
