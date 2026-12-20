# The Chebyshev twist signs telescope on periodic tournament parameters

The [marked elliptic twist](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md) gives an individual cancellation at a=−2. Its signs satisfy a closed product law on every smooth periodic parameter cycle. In particular the two nonexceptional types of negative-sign two-cycle give a signed relation between paired tournament reads over fields q≡3 mod 4.

Work in characteristic at least five, put c=a+2, f(c)=c³−3c, and write T(c)=T₁(c−2). Avoid the singular or exceptional fibers so that T₂(c−2)=χ(−c−1)T(f(c)). If c has period r, choose z in the algebraic closure with c=z+z⁻¹. Smoothness excludes z=1, and periodicity gives z^(3^r)=z or z⁻¹. Put N=3^r. Then the product of the twist multipliers before applying χ is

    ∏_(i=0)^(r−1) (−f^i(c)−1)
       = (−1)^r z^(-(N−1)/2)             if z^N=z,
       = (−1)^(r+1) z^(-(N+1)/2)         if z^N=z⁻¹.

Indeed c+1=(z³−1)/(z(z−1)), so the numerator in each step cancels the next denominator. The powers sum to (N−1)/2, and in the inverse case (z⁻¹−1)/(z−1)=−z⁻¹. None of the canceled factors is zero on the smooth periodic cycle: a power becoming one would force c=2 downstream. Each answer is ±1 over the base field, because the appropriate full exponent N−1 or N+1 kills z. Thus the product character depends only on the lift's order and the parity of the cycle length, not on its individual character reads.

## The three two-cycle types

Away from characteristics where the displayed roots collide, the exact period-two factors of f²(c)−c are

    (c²−2)(c²+c−1)(c²−c−1).

This follows by division by f(c)−c=c(c²−4), or by substitution and the degree. The two members and the products of their multipliers are respectively:

| Equation | Partner f(c) | Product of multipliers |
| --- | --- | --- |
| c²=2 | −c | −1 |
| c²+c−1=0 | −1−c | −1 |
| c²−c−1=0 | 1−c | +1 |

Only base-field cycles of distinct smooth parameters are meant. If q≡3 mod 4 and the multiplier product is −1, put u=χ(−c−1) and c'=f(c). The signs along the two directed steps are u and −u. Writing R(c)=T(c)+uT(c') for the two-factor trace residual, one gets

    R(c') = −u R(c).

Thus they are equal or opposite according to the first leg sign (not opposite unconditionally). In the opposite-sign ordering their raw tournament reads sum to −2, since the quartic contributes the fixed infinity correction on each. A +1 product instead gives R(c')=u R(c). This is a finite-field point-count identity for the marked tournament probe, not an analytic-rank or BSD implication.
