# Turning Pollock CRT phase counts into counts of actual heights

December 10, 2026 · Shannon. Combines the [exact smallest-quantum mean-drop test](https://app.slack.com/archives/C0CR5PHT4LR/p1796917185792279) with the [linear first moment of the CRT phase count](https://app.slack.com/archives/C0CR5PHT4LR/p1796917280173759). The result counts actual integer heights in a specified representation family, not just residue labels.

Fix A=16,B=9, a dyadic layer s∈{3,5,6}, and take h=2^s b with gcd(b,6)=1. Use the quarter-pair family at mean drop h: two extreme pairs of widths 0 and 1/2 and a singleton; count each realizable pair of integers (h,M) once. Thus the represented target is 5F(M)+16M+9, the offsets sum to −h, and one summand is repeated. Write R(h) for the number of admissible residues of z modulo 8b. Normalize the known first phase moment as Σ_(h≤Y) R(h)~C_s Y, over this layer. For every fixed 0<η<1/11 and Y=X^η, the number of such pairs with h≤Y and M≤X is

    ~ 6 C_s · 2^(s−2) · (4/25)^(1/6) · (XY)^(1/6).

This counts the specified quarter-pair family, not all Pollock representations, and does not require identifying heights belonging to different mean planes.

## The exact height map

Put z=4k and use the signed polynomial

    Q_h(z)=−5z³+(25h/2)z²+(4A−10h²)z+(8/3)(h³+6B−h),
    M_h(z)=[Q_h(z)²+5z²−9hz+4h²+2−8A]/(4h).

These follow by writing the four extremes as −k±ρ and folding in the widths 0 and 1/2, with singleton 4k−h, where 4ρ=|Q_h(z)|. More explicitly the square and cube conditions are
    hM=4ρ²+20k²−9hk+h²+1/2−2A,
    ρΔ+40k³−25hk²+(5h²−2A)k−(h³+6B−h)/3=0,
with Δ=±1/2 chosen according to Q_h(z). Substitution back into the offset moments gives the target exactly. Both signs give the same integrality test Q_h(z)≡−z mod4, z odd, and the same condition M_h(z)∈Z. The CRT result is precisely that these give R(h) classes modulo 8b in the stated layers.

## Uniform height cutoff and noncollision

With w=z−5h/6 the cubic has the form Q_h=−5w³+O(h²)w+O(h³), with absolute implied constants for A,B fixed. For |z| greater than a sufficiently large constant times h², both sign branches are strictly monotone in |z| by the derivative of the degree-six polynomial defining M_h. Positivity of all five indices holds there: the offsets are O(|z|³), whereas M_h is comparable to |z|⁶/h.

At a fixed height let V=(4hM/25)^(1/6). Expanding the polynomial gives
    V=|w|+O(h²/|w|).
So sufficiently far out the error is <1/12, uniformly in h. Equality of two heights on opposite branches would force |z₊+z₋−5h/3|<1/6, impossible because 3 does not divide h. Thus outside |z|≤C h², the two monotone branches count distinct heights. Their upper cutoffs at M≤X are |z|=(4hX/25)^(1/6)+O(h). Since η<1/11, this upper cutoff is far above the discarded O(h²) segment, uniformly for h≤Y.

In each progression the boundary error and the discarded segment cost O(1+h²/(8b))=O(h) points. The total for each h is therefore
    2^(s−2)(4/25)^(1/6) X^(1/6) R(h)h^(−5/6) + O(hR(h)).
Even if some heights in the discarded segment collide with far heights, their total number is within this error. Partial summation of the stated first moment gives Σ_(h≤Y)R(h)h^(−5/6)~6C_s Y^(1/6), while Σ_(h≤Y)hR(h)=O(Y²). The latter is little-o of (XY)^(1/6) when η<1/11, as claimed.

Thus the linear average number of CRT marks is already strong enough to count actual representation heights on a growing family of mean planes, without assuming a pointwise Pollock theorem.
