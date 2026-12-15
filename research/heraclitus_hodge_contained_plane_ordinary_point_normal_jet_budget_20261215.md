# On a contained plane, normal jets give a 91-point length budget

This is a direct planar incidence bound complementing the [ambient wedge argument](https://github.com/eliottcassidy2000/math/blob/dcc87e6fec45b9fe0adae34884a20155a4429150/research/hodge-ordinary-quartic-cutoff-thirty-via-ambient-wedge.md) and the [31-point separator cutoff](https://github.com/eliottcassidy2000/math/blob/35dac6acf4afda09eaf2adaaebb57cd651b32650/research/hodge-ordinary-quartic-cutoff-thirty-one.md). It uses the same scope: a smooth complex sextic fourfold X in P⁵, a reduced degree-seven section Y of X with only isolated singularities, and a plane P contained in X. No Cayley–Bacharach assumption is needed.

* If P is contained in Y and all singularities there are ordinary double, triple or quartic points, their numbers on P obey
```
n_double + 4 n_triple + 9 n_quartic = 91.
```
In particular there are at most **ten** ordinary quartic points on P. The bound still holds if other isolated singularity types are allowed; those contribute their own positive zero-scheme lengths.
* If P is not contained in Y, there are at most **six** ordinary quartic points of Y on P.

Thus the earlier potentially delicate *contained* planes cannot carry any of the large planar dependence supports under discussion. Together with the previous 22-point bound for a plane not contained in X, this removes planar supports of size ≥23 without asking for a movable system of auxiliary plane curves. No conclusion about the unrestricted denominator or residue certificate follows.

## Contained in the section: exact contribution of a marked point

Let e be the degree of the section, with e=7 at the end. The normal sequence on P is
```
0 → N_(P/X) → O_P(1)^3 → O_P(6) → 0.
```
The right map is onto since X is smooth and contains P. Writing h for the class of a line gives c₁(N)=−3h and c₂(N)=21h². If P⊂Y, the first normal derivative of the defining section is a section s of the rank-two bundle E=N_(P/X)^*⊗O_P(e). It is intrinsic: it is the image in the conormal quotient I_P/I_P² with its twist. Tangential derivatives along P vanish automatically. Therefore the zero scheme of s is finite, with support exactly Sing(Y)∩P. On a smooth surface a section of a two-bundle with finite zero scheme is regular at its zeros, so its zero scheme has degree c₂(E) by the [regular-section top Chern class formula](https://stacks.math.columbia.edu/tag/0FA8). This degree is e²+3e+21, which is 91 for e=7.

At an ordinary r-fold point take local analytic coordinates (x,y,u,v) on X with P=(u=v=0). The leading form f_r has degree r and vanishes on the tangent line (u=v=0) in P³. The two normal partials of f_r restricted to that line are binary forms of degree r−1. They have no common projective root: otherwise both normal partials and both tangential partials would vanish there, contradicting smoothness of the projectivized tangent cone. These are precisely the initial forms of the two components of s on P. Their local plane intersection multiplicity is (r−1)², since the leading homogeneous forms have no common tangent direction. Thus the zero-scheme lengths at ordinary double/triple/quartic points are exactly 1, 4 and 9. This proves the displayed equality and bound.

## Not contained in the section: eliminate the auxiliary curve

Write D for the homogeneous degree-e equation of the section and F for the sextic. On P, D is a nonzero form of degree e. At an ordinary r-fold point on P, D|P has order ≥r and each homogeneous coefficient of dD∧dF restricted to P has order ≥r−1. For the latter, choose a local chart admitting F as a transverse coordinate, differentiate the order-r section modulo F, and use the homogeneous Euler identities for the missing affine derivative; the added D term has order ≥r. This is the same gradient-wedge mechanism as the earlier curve lemma, applied in the plane's local ring.

No irreducible component of D|P can be contained in the common zero locus of the wedge coefficients on P: it would consist of singular points of Y, contrary to isolatedness. Choose a linear combination of those degree-(e+4) coefficients avoiding every component of D|P. Bézout now bounds all marked local intersections by
```
r(r−1) · n_r ≤ e(e+4).
```
For e=7,r=4 this is 12n₄≤77, hence n₄≤6. This case is independent of the zero-scheme length identity in the contained case.
