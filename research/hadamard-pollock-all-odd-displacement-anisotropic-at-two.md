# The all-odd Pollock displacement has an exact dyadic quadratic obstruction

Use the [three-axis dictionary](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md). In the symmetric exchange with signed odd triples v+w and v-w, fix w=(a,b,c) with a,b,c all odd, and vary even v in the plane w·v=0. The signed tetrahedral correction is

    C(v) = abc + Q_w(v),
    Q_w(v)=c v1 v2 + b v1 v3 + a v2 v3.

This includes [the hexagonal family](https://github.com/eliottcassidy2000/math/blob/50917599c9ac7f0ae05f9749fb0de88893e32201/research/weil-pollock-odd-exchanges-exact-index-cap-table.md) when w=(1,1,1), up to sign. For every nonzero integral vector v in the plane (without evenness required) the exact identity is

    v2(Q_w(v)) = 2 min_i v2(vi),  with v2(0)=infinity.

Indeed strip out the common maximal power of two. Orthogonality to odd w forces even parity sum in the primitive vector, and primitivity means it has exactly two odd coordinates. Exactly one of the three terms of Q_w is then odd. Restore the common square to obtain the formula. In particular the restriction is anisotropic even over Q_2, by the same normalization.

Thus the correction's distance from abc has only even dyadic valuations, and a primitive even midpoint (one coordinate not divisible by four) gives C(v)=abc+4 mod 8. More strongly, **no nonconstant rational affine line of such midpoints can make the correction linear**: its t^2 coefficient is Q_w evaluated at the direction, which cannot vanish. Therefore a fixed all-odd displacement cannot give a simple affine-line family of prime corrections by reducing to a linear progression. The conclusion is specific to this displacement coset and to affine variation; it does not rule out nonlinear parametrizations, different cosets, or any odd correction individually.

The exact identity concerns tetrahedral and fixed-moment exchanges, not Pollock target coverage.
