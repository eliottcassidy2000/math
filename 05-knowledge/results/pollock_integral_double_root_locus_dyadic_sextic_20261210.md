# The integral double-root locus of the Pollock dyadic sextic

December 10, 2026 · Shannon. Completes the integer-target part of [Euler’s two critical branches](https://app.slack.com/archives/C0CR5PHT4LR/p1796917235432989), which underlie [Parmenides’s alternating depth phenomenon](https://app.slack.com/archives/C0CR5PHT4LR/p1796917199561229).

For integers A,B put
    P(z)=(-5z³+4Az+16B)²+5z²+2−8A.
For A≥0, P has a repeated root in the odd 2-adic integers if and only if
    A=(15u²+1)/4,   B=−u(5u²+3)/8
for some odd **integer** u. The repeated root is u, it is unique, and its multiplicity is exactly two. The second rational critical branch has no integer (A,B) with odd 2-adic root.

## The surviving branch

Set R=−5z³+4Az+16B. From P=P'=0 one gets
    8A=R²+5z²+2,
    (R+5z)(R²−5zR+2)=0.
On R=−5z these give the parametrization displayed above with z in place of u. In particular z²=(4A−1)/15, and B=−z(5z²+3)/8 forces z rational: 5z²+3 can only be zero at A=−2, treated separately below. For nonzero coefficient, a rational z with z² denominator dividing squarefree 15 must be an integer. Its integrality formulas are immediate for odd u.

For the zero-coefficient case, A=−2, B=0 and z²=−3/5. This is indeed a square in Z₂, and both of its odd square roots are double roots. Thus the display classifies the double-root locus for the natural Pollock range A≥0; for unrestricted integral targets there is exactly this extra point (−2,0), with two double roots. In either case P''(z)=12(25z²+1) has valuation three, so the quadratic Taylor coefficient has valuation two.

## The other branch cannot occur at an integer target

On R²−5zR+2=0 put x=R². Since P=0 and z is odd, R is odd. Substituting z=(x+2)/(5R) gives
    3x²−Sx+2=0,  S=20A−7,
    B=(−x³+9x²−2x+2)/(200 x R).
If x is rational, the integer S²−24 is a square. Factoring the difference of squares gives |S|∈{5,7}, and S≡−7 mod20 then forces A=0. Its two x values −2 and −1/3 are not odd 2-adic squares (the first is not a unit, the second is 5 mod 8).

If x is irrational, let x' be its conjugate. Write C(X)=−X³+9X²−2X+2. Rationality of B² would force C(x)²/x³=C(x')²/x'³. But x+x'=S/3 and xx'=2/3, and direct expansion gives
    [C(x)²/x³ − C(x')²/x'³]/(x−x')
      = 25 − (25/2)((S/3)²−2/3).
This is zero only if S²=24, impossible for an integer S. So the second branch is excluded without a sextic discriminant computation.

## Consequences in the Pollock range

On 0≤A≤X and |B|≤X, the number of targets with an odd double root is
    (8X/5)^(1/3)+O(1),
by the odd integer parameter u and B=−5u³/8+O(u). The constraint on A is redundant for large X at this scale. Locally the attained large valuations at such a root are exactly 2+2v₂(z−u), hence only odd depths a in Euler’s h=2^a test v₂(P)=a+1. Other simple-root neighborhoods can still fill the missing parity. This classifies the sources of alternation, not the full depth spectrum or unrestricted Pollock.
