# Exact optimal split for the fair guarded XOR, and for all biases at even size

This sharpens the [entropy comparison](https://github.com/eliottcassidy2000/math/commit/e328d02dfb58edb5e51ffeba5df058493b701d02) and uses the [signed shell polynomial](https://github.com/eliottcassidy2000/math/commit/da331c43663e9752c2191ab153e75a8642da6ae5). For total size N and spare count r, the exact offline fair-for-all-bias rejection at actual bias p is the coefficient l¹ norm of
```
P(z)=(1−p−pz)^(N−r)(1−p+pz)^r.
```
It is physically attained with one word-dependent swap by the [layerwise matching](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da).

**Even size, any interior bias:** the unique optimum among all splits is r=N/2, with rejection ((1−p)^2+p^2)^(N/2). Indeed at z=i both factors have modulus sqrt((1−p)^2+p^2), so the coefficient norm is at least that value for any split. The balanced polynomial is completely even with alternating coefficients and attains equality. Any imbalance has a nonzero linear coefficient, which contributes in an imaginary direction at i while the constant coefficient contributes in the positive real direction. Hence triangle inequality is strict. In particular the naive paired extractor already attains the best possible split on an even total bank, not just the best exponential rate.

**Odd size, fair bias:** the only optimal splits are r=(N−1)/2 and (N+1)/2. The exact minimum is 2^(-floor(N/2)). Strip the common scale 2^(-N); the resulting polynomial Q=(1−z)^(N−r)(1+z)^r at i has modulus 2^(N/2) and angle an odd multiple of π/4. Apply triangle inequality separately to the even and odd terms. The coefficient norm is at least |Re Q(i)|+|Im Q(i)|=2^((N+1)/2). A split differing by one attains this by Q=(1−z²)^floor(N/2)(1±z).

For strictness when the difference d exceeds one, replace z by −z if needed so Q=(1−z²)^min(r,N−r)(1+z)^d. If equality held, the adjusted coefficients of its even part Re Q(i√u) would all be nonnegative: they must share one sign and the constant coefficient is 1. But for positive u this polynomial equals (1+u)^min(r,N−r) times Re(1+i√u)^d. It vanishes at u=tan²(π/(2d))>0 when d>1, a contradiction to its positive constant and nonnegative coefficients. The proof does not assert optimality at odd sizes for nonfair p, nor a bounded read or online deadline result.
