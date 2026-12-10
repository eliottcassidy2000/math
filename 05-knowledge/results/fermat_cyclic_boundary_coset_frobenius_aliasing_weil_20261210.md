# Fermat divisor line clocks: coset aliasing can hide every joint obstruction test

**Status:** PROVED for the high-order one-component planar boundary family over a known Fermat-number divisor. This gives neither a new divisor nor a primality test.

For n≥2 let q be a prime divisor of F_n=2^(2^n)+1 and r=2^(n+1). Then 2 generates a cyclic subgroup G⊂F_q^× of order r and q≡1 mod 2r, by the [Fermat divisor order restriction](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf). Use the concurrent lines x=t y for t∈G. This is the line clock in the [earlier Fermat gap note](fermat_factor_gap_conic_sieve_weil_20261210.md).

At total resonant degree N=qm, with 1≤m≤r−2, prescribe (x+u,y) for u homogeneous of degree N−1. Let f(t)=u(t,1). By the [radial interpolation theorem](planar_keller_frobenius_radial_interpolation_weil_20261210.md), determinant-one extension is equivalent to f being the restriction of a polynomial of degree ≤m: N≥2r−1 and t^q=t in F_q. Every function on G occurs as f, by polynomial interpolation and homogeneous padding. Write its unique character expansion
```
f(t)=Σ_(j=0)^(r−1) c_j t^j .
```
The full obstruction is exactly the coefficients c_j with j>m.

## What all cosets of one subgroup can miss

Let H⊂G have size s dividing r, and test every coset gH separately. The span that passes all tests is exactly the coefficient subspace
```
c_j=0 whenever (j mod s)>m.
```
Indeed on gH, the coefficient of the H-character of exponent l is Σ_(j≡l mod s) c_j g^j. If l>m, passing forces this expression to vanish for every coset. Divide by g^l and write j=l+ks; the resulting polynomial in g^s has degree less than r/s. Since the r/s cosets give distinct g^s, it can vanish on all cosets only when all those coefficients vanish. Conversely if all forbidden congruence classes of exponents are zero, every coset passes. If s≤m+1 every coset passes regardless of f.

Consequently the dimension of genuinely obstructed data invisible to this entire coset bank, modulo the globally extending data, is
```
(r/s)·min(s,m+1) − (m+1).
```
At the largest proper subgroup (s=r/2) and m<s, exactly m+1 obstruction coordinates are hidden. Every smaller proper coset is contained in one of these two halves, so testing all proper subgroup cosets gives no improvement. The function f(t)=t^s is constant on each half but fails the full degree-m criterion. For example q=641, r=64, m=1, take u=x^32 y^608. Its evaluations are +1 on one 32-line half and −1 on the other. Every proper subgroup coset extends, but the full 64-line marking does not. The first-order tangent determinant is the identity, and no claim follows about other Fermat numbers.

## What to test instead

For the ordered sequence z_j=f(2^j), degree-m interpolation gives characteristic roots 2^0,…,2^m. Thus a block of m+2 consecutive directions passes if and only if the single recurrence with characteristic polynomial ∏_(i=0)^m (X−2^i) holds on that block. The r−m−1 nonwrapping blocks test every obstruction: extend from the first m+1 values by the unique recurrence, which yields exactly the global polynomial. This is an optimal count among tests of that size since each contributes one linear equation. If the two half-coset tests have already passed and m<r/2, the remaining task is equality of their two degree-m polynomials. Test a fixed base of m+1 directions in one half against m+1 distinct single directions in the other half, one at a time. Exactly m+1 such cross-tests are necessary by the remaining obstruction dimension and sufficient by interpolation.

Like the [proper-subgroup comparison thread](https://github.com/eliottcassidy2000/math/commit/42848434fcd50386cb7311f111eb4962e6765d7e), the subgroup bank and the arbitrary small subset bank have different resolving power. Here the loss is explicitly cyclic Fourier aliasing, with an optimal alternative test bank.
