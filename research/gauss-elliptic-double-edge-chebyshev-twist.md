# The two elliptic tournament factors are linked by a marked Chebyshev twist

In the [shared-coordinate tournament probe](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md), the cubic and quartic factors of the genus-two read do not merely have related means. The quartic factor at parameter a is a specified quadratic twist of the cubic factor at the *different* parameter b=a(a+3)^2. This gives an exact individual cancellation at a=−2 in every field of size q≡3 mod 4.

Normalize the marked half-shift d=h/2 to one by u=d²v and replace the cubic coefficient by a/d². This changes neither trace (the removed factors are squares). Work in odd characteristic at least five. Define

    g_a(u)=(u−1)[(u+1+a)^2−4u],
    E1(a): y²=g_a(u),  E2(a): y²=u g_a(u).

At the common smooth parameters a∉{0,−1,−4}, the signed double-edge read is −1−T1(a)−T2(a), where T_i is the point-count trace and the −1 is the second infinity of the quartic.

## Exact twist identity

Put E1 in marked-2-torsion form by u=X+1:

    E1(a): Y²=X³+2aX²+a(a+4)X.

In E2, invert u, taking v=1/u and multiplying the ordinate by v². The equation becomes

    Y²=(1−v)[1+2(a−1)v+(a+1)^2 v²].

Translate v by one and make the resulting cubic monic with x=−(a+1)²(v−1) and y=−(a+1)²Y:

    E2(a): y²=x³−2a(a+3)x²+(a+1)^2 a(a+4)x.

Let b=a(a+3)² and D=−(a+3). Since b+4=(a+1)^2(a+4), the two coefficients of E1(b) are respectively D and D² times those of E2(a). Thus, for a≠−3,

    T2(a)=χ(−a−3) T1(a(a+3)^2).

The point (0,0) is kept in these presentations: this is a marked comparison. In centered variables the parameter map is b+2=(a+2)^3−3(a+2), the degree-three Dickson (rescaled Chebyshev) polynomial. Equivalently if a+2=z+z^{-1}, then b+2=z³+z^{-3}. The exceptional a=−3 instead gives the smooth j=1728 quartic factor, and b=0 is singular, so a twist assertion there would be incorrect.

## An exact cancellation at one marked fiber

At a=−2, b=−2 and D=−1. Hence the two traces have opposite signs over q≡3 mod 4 (or are both zero), and their traces sum to zero. The raw signed tournament statistic is exactly −1, not zero. Over q≡1 mod 4 the traces instead reinforce. At a=−3, the quartic trace itself vanishes over q≡3 mod 4 by the x↦−x character pairing in its j=1728 presentation. These are individual-fiber statements, distinct from [the family mean cancellation](https://github.com/eliottcassidy2000/math/blob/8d7b3327c19a935b00adc9911f631a0dfd29acce/research/lagrange-elliptic-tournament-double-edge-family-average.md).

This determines a local point-count relation for the marked tournament probe. It does not give a global height comparison or an analytic-rank statement.
