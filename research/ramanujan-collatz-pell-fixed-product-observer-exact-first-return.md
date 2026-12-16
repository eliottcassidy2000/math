# One fixed product mark reads the full dyadic Pell clock

The [one-coordinate clock](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md) can miss a factor of four. The [parity-selected one-bit clock](https://github.com/eliottcassidy2000/math/blob/91d94f193e609ac420f53ba2aed4c4d0f2cd55e1/research/collatz-pell-one-bit-adaptive-full-clock.md) repairs this by switching coordinates. There is also a **fixed nonlinear observable**, with no phase selector, and its full scalar value has the correct first return, not merely the correct stream period.

Let M=[[u,Dv],[v,u]], with (D,u,v)=(2,3,2) or (6,5,2), and (x,y) primitive modulo powers of 2. In sector 6 use F(x,y)=xy. In sector 2 use

    F(x,y) = xy + 2 * [ x even and y = 3 mod 4 ].

At every precision 2^a, F(M^t w) first returns to F(w) exactly when M^t w first returns to w. Moreover the top bit of F mod 2^a has the same period as the entire vector stream. This does not reconstruct the integer vector or certify any Pell lift of a fixed Collatz word.

## Exact return valuation

For t=2^j, j>=1, write M^t=[[U,DB],[B,U]]. The usual Pell doubling identity gives v2(B)=j+1 and v2(U−1)=2j+2. Consequently the vector difference has minimum valuation j+1 for x odd, and j+2 for x even (then y is odd). In the product difference

    (x+Δx)(y+Δy)−xy = xΔy+yΔx+ΔxΔy,

the unique term of smallest valuation is xΔy for x odd and yΔx for x even. The correction in sector 2 is unchanged on an even shift because y mod 4 is unchanged. Thus scalar and vector return valuations agree at every nontrivial power-of-two shift.

For one step, the uncorrected product changes by 2(3x²+8xy+6y²) in sector 2 and 2(5x²+24xy+30y²) in sector 6. These have valuation one for x odd and two for x even. In sector 6 these are already the vector valuations. In sector 2 the vector valuation is always one. If x is even, y is odd and one step changes its class by 2 mod 4; the correction changes by ±2, making the scalar difference valuation one. This low-precision correction is genuinely needed: the uncorrected product is constant at (0,1) modulo 4 on its nontrivial two-cycle in sector 2.

For an arbitrary positive t, put j=v2(t). The shift is an odd number of shifts by 2^j. Vector increments have the same nonzero leading vector modulo 2 at every such hop, since M≡I mod 2. Scalar increments also have the same leading bit (one), with the valuation just proved unchanged along the orbit because x parity is invariant. Summing an odd number preserves both minimum valuations. This proves the first-return assertion. At half of a nontrivial full cycle the scalar difference is exactly 2^(a−1) modulo 2^a, so the top bit flips and has the full vector period. For a trivial full cycle every observation is constant.

A replay checked the **first scalar equality** rather than just the scalar stream period, across 11,262 primitive examples in the two sectors through modulus 2048. For sector 3 the existing linear x and y observers already have the full stream period; no nonlinear repair is needed for that objective.
