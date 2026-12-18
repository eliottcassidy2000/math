# The odd equal-tag conic algebra has a nine-relation presentation

For 2h+1≥3 distinct rational marks on a split smooth conic over a field of odd characteristic, the [equal-tag theorem](https://github.com/eliottcassidy2000/math/blob/853c071a84a79a6420f98a7f161a11ee8f7507fd/research/marked-conic-equal-tag-generators-arbitrary-number-of-views.md) gives eight minimal generators. Here are **nine explicit relations generating the full defining ideal**, in every plane degree. This is the odd counterpart of the [even-mark scroll](https://github.com/eliottcassidy2000/math/blob/ed6045cb41da0ef62c836d8d5a0e72b257cebbaa/research/ramanujan-witt-even-conic-marks-scroll-relations-and-singular-locus.md); it is not a presentation for the full original Witt carrier. Minimality of these nine relations is not needed here.

Use Q=XZ−Y² and the conic parametrization (X,Y,Z)=(s²,st,t²). Let L(s,t) be the product of the binary factors for all the marks. Choose plane forms P,R of degree h giving L=sP+tR on the conic, by splitting the odd binary monomials and lifting the even parts. Put
```
F0=XP+YR,  F1=YP+ZR,  F=XP²+2YPR+ZR²=P F0+R F1.
```
For the tag parameter T, use the five positive-tag variables
```
A=F0 T, B=F1 T, C=F T², U=Q T, V=Q T²
```
together with X,Y,Z. The nine relations are
```
XB−YA = R U,       YB−ZA = −P U,
A²−XC = −R² V,     AB−YC = PR V,      B²−ZC = −P² V,
UA = F0 V,         UB = F1 V,        U² = Q V,
UC = (P A+R B) V.
```
All are weighted homogeneous and hold by the polynomial formulas, without inverting a plane or chart coordinate.

## Completeness from the boundary and one conic layer

On Q=0 the first three coordinates and A,B,C restrict to s²,st,t²,sLT,tLT,(LT)². As a K-algebra these are the second Veronese on s,t,LT. The latter three inputs s,t,LT are algebraically independent, because L is a nonzero polynomial and T is independent. The Veronese relations are the six pairing switches (symmetric 3-by-3 minors). To see completeness there, sort all letters in a product of pairs and re-pair adjacent letters; swapping partners in two pairs suffices and the sorted multiset is exactly the resulting binary-monomial datum. Modulo (Q,U,V), the five displayed relations involving A,B alone, together with Q=0, are those six switches.

For induction back to the plane, the listed relations also imply
```
QA=F0 U, QB=F1 U, QC=F V.
```
The first two follow by multiplying and subtracting the first two displayed equations. For the third, take X times the B² relation plus Z times the A² relation minus 2Y times the AB relation. The left quadratic expression in A,B reduces via the first two relations to (P A+R B)U, which is F V using UA,UB. The result is 2(QC−F V)=0, and the field has odd characteristic.

A homogeneous relation of plane degree m and tag n can now be reduced modulo the displayed equations to an element of (Q,U,V), using the boundary Veronese presentation. If n=0, pull out Q. If n=1, pull out U, using QA=F0 U and QB=F1 U; a Q times U term already has this factor. If n≥2, pull out V: Q times any available tag-two variable reduces via QC=F V, or already contains V; Q times two tag-one variables reduces using QA,QB followed by UA,UB,U². Similarly U times any positive-tag variable reduces using UA,UB,U²,UC, or already includes V. This exhausts every monomial in (Q,U,V) of tag at least two. Since Q,QT,QT² are nonzero in the target polynomial domain, the remaining factor is itself an actual relation of degree m−2. Induction proves completeness. The same boundary restriction and conic division, applied to images rather than relations, gives generation of the full tagged algebra.

The [independently marked three-point presentation](https://github.com/eliottcassidy2000/math/blob/b64c5bf802820f489798556c380b7d8311da606e/research/witt-marked-conic-minimal-relations-27-40-6.md) retains separate mark moves and has 27,40,6 minimal relations by weight. Equal tags instead keep one binary factor L and only require the above conic transfers across its two odd lifts. No term is discarded from the conic kernel.
