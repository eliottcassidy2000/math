# A rational formula on the supercritical side of the finite period sum

The [subcritical Smith polynomial](https://github.com/eliottcassidy2000/math/blob/934410e7476d3dbcf8f5fb1998725b34de551e2d/research/absolute-shtuka-subcritical-orbit-zeros-smith-polynomial.md) has a counterpart for Re γ>b. Use the same assumptions: the near-identity defect has an integral affine zero and rank b≥1. There is a finite formula for the limiting supercritical normalizer, using the marked Smith data and the tame divisors; all its dependence on the p-primary phase is rational in x=p^(-γ).

Let N=u p^s be the full order at the base precision. In the [exact-order decomposition](https://github.com/eliottcassidy2000/math/blob/8f0be73170d8bc8ee5bc68b83f5d85146236eac6/research/absolute-shtuka-affine-period-smith-shared-divisor-blocks.md), fix D|u, and let d_I and r_I be the dimension and defect rank of all blocks whose order does not divide D. Put r_D=b−r_I. Define F_D(j) as the coefficient of p^(-bk) in Pr(T^(D p^j) X=X mod p^k) as k→∞, i.e. the marked Smith coefficient from the [supercritical law](https://github.com/eliottcassidy2000/math/blob/422901fc17556cef58369892d477f416895e2fb0/research/absolute-shtuka-supercritical-affine-orbit-limit.md). Then
```
F_D(j)= F_D(s) p^[r_D(j−s)]    for j≥s.
```
To prove this, excluded tame blocks are forced to zero at full precision and cost dimension d_I. Included blocks pay rank r_D, with valuation shift j−s in each image direction by the exact near-identity return identity. The total rank cost is b+d_I−r_I. If d_I>r_I the scaled coefficient vanishes. Otherwise the affine zero exists on the retained register: take an integral zero of the full affine defect and set unretained homogeneous blocks to zero. Each of the r_D finite Smith valuations then grows by j−s. This also covers r_D=0.

Consequently the limiting supercritical normalizer is
```
lim_(k→∞) p^(bk) E[P_k^(−γ)]
 = (1−x) Σ_(D|u) D^(−γ) [Σ_(a|u/D) μ(a)a^(−γ)]
   · [Σ_(0≤j<s) F_D(j)x^j + F_D(s)x^s/(1−p^r_D x)] .
```
Indeed double divisor inversion separates exact tame divisors from p-exponents: multiplication by 1−x takes the p-exponent differences and the finite inner sum takes the tame differences. The expression is holomorphic for Re γ>b. Convergence is locally uniform there, even uniformly on closed bounded intervals of real parts with arbitrary imaginary parts: for each fixed period the absolute complex weight only depends on the real part, and the same summable shell bound as in the supercritical law gives uniform tails.

In particular, when u=1 the limit is literally rational in x. For arbitrary u it is a finite sum of such rational functions multiplied by finite tame phase factors. A zero of this limiting function gives zeros of the finite sums near it by Rouché, counted with multiplicity. This concerns a local finite period sum, not an arithmetic L-function.
