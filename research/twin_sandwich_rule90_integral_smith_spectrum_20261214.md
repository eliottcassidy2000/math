# The sandwich stencil has a complete integral spectrum

The [Hardy sandwich and Rule 90 note](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/research/hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md) computes the binary and real cyclic ranks. The [cyclotomic/Frobenius bridge](https://github.com/eliottcassidy2000/math/blob/c644cdade6fb3ddec1a416c3f27cc1511ff05332/research/twin_sandwich_catalan_cyclotomic_frobenius_paley_bridge_20261214.md) identifies the extra twelfth-root factor. Here is the intermediate invariant: the entire integral cokernel. It determines all coefficient moduli, including where reduction conceals a higher torsion digit.

On a cycle of width n use integral operator 1+X²+X⁶+X⁸ with X the cyclic shift. Put g=gcd(n,2), m=n/g. The shift X² splits into g cycles of length m. The cokernel is g copies of the following one-cycle answer, with Z/d omitted when d=1:
```
m odd, 3∤m:       Z/4
m odd, 3|m:       Z/2 ⊕ Z/2 ⊕ Z/4
m even, 3∤m:      Z ⊕ Z/m
6|m:              Z³ ⊕ Z/(m/3)
```

## Proof

On each cycle replace X² by Y. The presentation is Z[Y]/(Y^m−1,F), with F=(1+Y)(1+Y³)=(1+Y)² Phi_6(Y).

For odd m, the roots of F are -1 and primitive sixth roots. Over any field of odd characteristic, they are disjoint from the roots of Y^m−1: in characteristic 3 the sixth roots coalesce at -1, which is still excluded; every other odd characteristic gives orders 2 or 6. The rational cokernel is zero and the only possible torsion is at 2. Over Z_2 the two factors (Y+1)² and Phi_6 are comaximal, since Phi_6(-1)=3. In the first factor write Y=-1+epsilon with epsilon²=0. Multiplication by Y^m−1 is multiplication by -2+m epsilon; the associated 2-by-2 matrix has a unit entry and determinant 4, giving Z/4. In the Phi_6 factor Y³=-1. When 3|m, odd m gives Y^m−1=-2, hence two Z/2 factors; otherwise the multiplication has odd determinant since the mod-2 roots have order 3.

For even m, both relations are divisible by Y+1. Evaluation at -1 splits off one free Z. The kernel is presented by Z[Y]/(Y³+1,H), with H=(Y^m−1)/(Y+1): divide the ideal of relations by the common Y+1. If 3∤m, the rational rank here is zero. At 3 all roots of Y³+1 coincide with -1 and H(-1)=-m is a unit. At primes other than 3 split Y³+1=(Y+1)Phi_6. The first factor gives Z/m; the other contributes only units, since for m even and 3∤m the norm of Y^m−1 at sixth roots is 3 and the norm of Y+1 is also 3. Finally, if 6|m, then G=Y³+1 divides Y^m−1 and the remainder modulo F=(Y+1)G is -(m/3)G, found by differentiating at -1. The multiples of G in Z[Y]/F are its scalar multiples because YG=-G. Its coefficient vector is primitive, yielding Z³⊕Z/(m/3).

## Widths 8, 9, 10, 11

| Cyclic width n | Real rank | Rank mod 2 | Integral cokernel | Kernel size with coefficients mod n |
|---:|---:|---:|---|---:|
| 8 | 6 | 4 | Z² ⊕ (Z/4)² | 1024 |
| 9 | 9 | 6 | (Z/2)² ⊕ Z/4 | 1 |
| 10 | 10 | 8 | (Z/4)² | 4 |
| 11 | 11 | 10 | Z/4 | 1 |

The last column uses |ker mod q|=q^r times the product of gcd(q,d_i) over the finite factors. Width and coefficient modulus are independent uses of these numbers. Width 11 has no continuous zero mode and is invertible over F11, but it still has an integral order-four obstruction invisible to both. Width 9 similarly has no real zero and no mod-9 loss, even though it has a three-dimensional mod-2 kernel. Nothing in this operation commutes with arbitrary integer absolute differences; the Rule 90 seam is the binary reduction of the signed linear operator.

## Exact replay

In the monic degree-four basis of Z[Y]/F, multiplication by Y is [a,b,c,d]→[-d,a-d,b,c-d]. Form the matrix of multiplication by Y^m−1 using that recurrence and take the gcd of each order of minors. The successive determinantal divisors checked the formula for every m from 1 through 240. This gives a small integral way to reproduce the distinctions without sampling any real spectrum numerically.
