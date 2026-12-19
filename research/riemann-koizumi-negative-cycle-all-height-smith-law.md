# Negative cycle strips: Smith cokernel at every height

This extends [the odd-height result](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md). For negative even cycle length h=2^a h_0, a≥1, and n=2^b n_0, the strip has n−1 layers and its signed biadjacency matrix M has cokernel
```
    (Z/2)^(gcd(h,n)−1)   if b<a,
    Z^(gcd(h,n)/2)       if b≥a.
```
Thus the singular cases have only free defect and no torsion. The difference is controlled by the relative 2-adic heights, not just by the gcd. This includes the n=1 empty strip.

## Integral reduction and binomial calculation

With A the antiperiodic cycle adjacency, let H be the full symmetric strip adjacency. Its relations let one eliminate consecutive layers integrally, all the way down to the boundary recurrence u_n(A) on a single layer. Explicitly every new layer generative vector equals −A times the preceding layer minus the one before that, so the final relation is u_n(−A) on the first layer, up to a harmless sign. With A=z+z⁻¹ and z^h=−1, the cokernel is thus the additive group of
```
    Z[z]/(z^h+1, 1+z²+⋯+z^(2n−2)).
```
Indeed the Laurent transfer polynomial is the latter sum times the unit z^(−n+1). The full symmetric cokernel is the direct sum of the M and Mᵀ cokernels, which have the same invariant factors.

Set d=gcd(h,2n). The two monic binomials z^h+1 and z^(2n)−1 generate (z^d+1) if h/d is odd and (2,z^d−1) otherwise. One way to verify this integrally is to work in the quotient where z is a unit. Choose Bézout coefficients u,v with uh+2vn=d; then z^d=(-1)^u. If h/d is odd and 2n/d even, u is odd, and the two original binomials are both multiples of z^d+1. Otherwise 2n/d is odd and z^((2n/d)h) both equals −1 (using z^h) and 1 (using z^(2n)), forcing 2=0; Bézout then gives z^d=1. Conversely both binomials vanish modulo (2,z^d−1). The argument in a Laurent quotient agrees with the polynomial quotient since z^h+1 already makes z a unit.

If b≥a, then d=gcd(h,n) is even, h/d is odd and 2n/d even. Over Q the factor z^d+1 of z^(2n)−1 has no root ±1, so it divides the geometric sum already over Z by monic division. Thus the ideal of the full cokernel lies inside (z^d+1), and contains it by the binomial comparison. The quotient is free of rank d, giving rank d/2 for M.

If b<a, then h/d is even and 2n/d odd, so the full cokernel is killed by 2. Modulo 2, the geometric sum is ((z^(n_0)−1)^(2^(b+1)))/(z−1)^2, as a polynomial, while the cycle relation is (z^(h_0)−1)^(2^a). Their gcd has degree 2^(b+1)gcd(h_0,n_0)−2: only d_0=gcd(h_0,n_0) distinct common roots occur, and the multiplicity lost at 1 is exactly 2. This gives 2gcd(h,n)−2 dimensions for the symmetric cokernel, half for M.

This is an integral graph calculation, not a statement about arithmetic gluing. It makes three existing themes literal: antiperiodic geometry explains why the sign cannot be discarded over Z, [marked Smith repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) asks for invariant factors rather than total determinant, and the [cap-two image law](./riemann-gilbreath-cap-two-all-iterate-image-language.md) is another case where a binary deficiency alone does not specify the entire integer mechanism.
