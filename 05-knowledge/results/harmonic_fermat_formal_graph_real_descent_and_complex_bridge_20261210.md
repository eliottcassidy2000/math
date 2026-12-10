# Real descent and the first complex bridge in the formal Fermat graph

December 10, 2026. Continue the [two-family classification over \(\mathbb Q(t)\)](harmonic_fermat_formal_cyclotomic_bridge_obstruction_20261210.md). Put \(P_j=1+t^{2^j}\). For a number field \(K\subset\mathbb C\), let
\[
 R_K=K[t,t^{-1},P_0^{-1},P_1^{-1},\ldots].
\]
Vertices are \(y,1-y\in R_K^\times\); two distinct vertices are joined when their difference is a unit.

**Results.** Over \(\mathbb Q\) this graph is the complete graph on rational constants other than 0 and 1, together with isolated nonconstant vertices. Over *any real field* \(K\), all the dyadic vertices \(-t^d\), \(d=2^j\), remain isolated, even though more factors of the \(P_j\)'s can split. Over \(\mathbb Q(i)\) each of those same vertices is adjacent to the constant \(i\). More generally the bridge question over any number field \(K\) descends to the finite intersection \(K\cap\mathbb Q(\mu_{2^\infty})\); a real intersection rules out bridges, while an intersection containing \(i\) gives one. These are claims about formal identities, not numerical Fermat-prime nonexistence.

## Exact adjacency over the rationals

Set \(d,e\) to powers of two. All nonconstant vertices are in the six-cross-ratio orbit of a first-family state \(-t^d\) or a second-family state \(-2t^d/(1+t^{2d})\) by the preceding theorem. Cross-ratios preserve unit-difference adjacency, so it suffices to use one representative for the first vertex.

For later use, a polynomial unit over \(\mathbb Q\) is a nonzero constant times a product of \(t,P_j\) with nonnegative exponents. Its value at 1 divided by its leading coefficient is a nonnegative integral power of 2. In particular it never vanishes at 1.

* For \(-t^d\) versus the orbit of \(-t^e\), set \(S=t^d,T=t^e\). The first two difference numerators \(S-T,ST-1\) vanish at 1 or are zero identically; the others \(S+T+1,ST+T+1,ST+S+T,ST+S+1\) are monic and take value 3 at 1.
* For \(-t^d\) versus a second-family orbit put \(S=t^d\), \(A=2t^e,\ B=1+t^{2e},\ C=A+B\). The first two numerators \(SB-A,SA-B\) vanish at 1. The others \(SB+C,SA+C,SC+A,SC+B\) have value 6 at 1. All are monic except possibly \(SA+C\). If \(d>e\), its leading coefficient is 2, so the ratio is 3. If \(d=e\) it is \(3t^{2e}+2t^e+1\), whose leading and constant coefficients differ, impossible for a unit with no zero at 0. For \(d<e\) it is monic. A constant \(c\) cannot neighbour \(-t^d\) either: \(t^d+c\) has unequal constant and leading coefficients unless \(c=1\), which is not a vertex.
* For two second-family orbits write \(A=2t^d,\ B=1+t^{2d}\) and \(D=2t^e,\ E=1+t^{2e},\ F=D+E\). Compare \(-A/B\) to \(-D/E,-E/D,F/E,F/D,D/F,E/F\). The first two numerators \(BD-AE,BE-AD\) vanish at 1. The others \(BF+AE,BF+AD,BD+AF,BE+AF\) take value 12. All are monic except \(BD+AF\), which has leading coefficient 2 if \(d\ne e\) and 4 otherwise. None of the ratios \(12,6,3\) is a power of two. For a constant \(c\ne0,1\) compare \(t^{2d}+(2/c)t^d+1\). Viewed as a quadratic in \(t^d\), its two roots would have to be roots of unity of power-of-two order, with rational coefficients. The only such reciprocal root pairs are \(1,1\), \(-1,-1\), \(i,-i\), or \(1,-1\); the last pair has the wrong product. The \(1,1\) choice gives a forbidden puncture at \(t=1\); the \(-1,-1\) choice requires \(c=1\); the \(i,-i\) choice requires \(2/c=0\). So there is no constant neighbour.

All constants other than 0 and 1 are vertices and connect pairwise, and the cases exhaust the nonconstant edges.

## Why real coefficients cannot create a dyadic bridge

In a real coefficient field, the zeros and poles of any unit \(u\), except 0 and infinity, are on the unit circle. Complex conjugation pairs them with their inverses, so the rational-function quotient \(u(1/t)/u(t)\) has zeros and poles only at 0 and infinity. Thus it is \(t^{-a}\) for some integer \(a\); its scalar factor is 1 by evaluation at \(t=1\), not a puncture. Apply this to \(y,1-y\):
\[
 1=t^{-a}y+t^{-b}(1-y).
\]
If \(a\ne b\), this equation forces \(y\in\mathbb Q(t)\). A rational function whose divisors lie in the allowed punctures is already a unit of the original rational localization whenever it is a unit in the larger ring. If \(a=b\), the equation forces \(a=b=0\), so \(y(1/t)=y(t)\). Now the additional condition \(y+t^d\in R_K^\times\) gives
\[
 y+t^{-d}=t^{-c}(y+t^d).
\]
For \(c=0\) this is impossible, and for \(c\ne0\) it again forces \(y\in\mathbb Q(t)\). The rational graph classification then excludes the bridge. The conclusion applies to any field with a real embedding by carrying the entire identity through that embedding.

## Which part of the constant field can matter

For a fixed number field \(K\), let \(K_0=K\cap\mathbb Q(\mu_{2^\infty})\). Every monic irreducible factor of a \(P_j\) over \(K\) is the product of some of its roots of unity; hence its coefficients lie in \(K_0\). For a nonconstant \(y\) with unit complement, write the coprime numerator, complementary numerator and common denominator as constants times monomials in these factors and \(t\). The equality of the two numerators' sum to the denominator is a rank-two linear relation between three pairwise nonproportional polynomials over \(K_0\). Some \(2\times2\) coefficient minor is nonzero, so the coefficient ratios lie in \(K_0\), and \(y\in K_0(t)\). A constant bridge is also in \(K_0\): if \(t^d+c\) is a unit, every root \(\zeta\) is a power-of-two root of unity and \(c=-\zeta^d\in K_0\). In both cases the entire bridge condition descends to \(R_{K_0}\).

Finally, in \(\mathbb Q(i)\) the linearized cyclotomic identity
\[
 (t^d+i)(t^d-i)=1+t^{2d}
\]
makes \(t^d+i\) a unit. Since \(i\) and \(1-i\) are nonzero constants, \(i\) is adjacent to \(-t^d\). The same identity already works over the more arithmetic constant ring \(\mathbb Z[i,1/2]\). Thus the real/complex distinction concerns which conjugate-root factors the chart is allowed to separate, not merely the size of a residue catalogue.
