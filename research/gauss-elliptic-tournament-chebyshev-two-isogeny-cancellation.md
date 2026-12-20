# A second exact cancellation for the elliptic tournament probe

The [Chebyshev twist](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md) relates the quartic trace at a to the marked cubic trace at b=a(a+3)^2. There is a second comparison of cubic traces, supplied by quotienting by the marked rational 2-torsion point. Together they give a second rational cancellation fiber, a=−5. Work in odd characteristic at least five and keep the normalized half-shift equal to one.

## The involution on the cubic parameter

Write C_a: y²=x(x²+2ax+a(a+4)), with a≠0,−4, and T₁(a) its Frobenius trace. For general coefficients A,B the quotient by (0,0) has presentation

    y²=x(x²−2Ax+(A²−4B)).

Indeed on x≠0 send x to u=x+A+B/x and y to v=y(1−B/x²); then v²=u((u−A)^2−4B). This extends to the nonconstant isogeny sending the identity to the identity, so preserves Frobenius trace. For C_a the new coefficients are −4a and −16a. Let J(a)=−4a/(a+4), an involution. C_{J(a)} has those same coefficients multiplied by D and D² respectively, D=2/(a+4). Consequently

    T₁(J(a))=χ(2(a+4)) T₁(a).

This comparison is geometric, independent of the quadratic twist from the quartic inversion.

## Where the two comparisons meet

For common smooth a with a≠−3 and b=J(a), their combination gives

    T₂(a)=χ(−2(a+3)(a+4)) T₁(a).

The equation b=J(a), after dividing by a and clearing denominators, is

    (a+3)^2(a+4)+4=(a+5)(a²+5a+8)=0.

At a=−5 in characteristic ≥7 the multiplier is χ(−4)=χ(−1). Thus for q≡3 mod 4 the genus-two trace is exactly zero and the raw paired-tournament count exactly −1, as at the earlier fiber a=−2. For q≡1 mod 4 the two elliptic traces are equal. On the two possible roots of a²+5a+8, the multiplier simplifies to χ(−(a+2)), so the same test applies there with a marked square class. In characteristic seven the quadratic can have a repeated root; the pointwise identity remains valid. All equations here concern local finite-field counts; they give no information about arithmetic rank.
