# Radial tree phase law and multi-power center surcharge

## Closed radial phase, all regular degrees
Extend [Euclid's exact radial threshold](https://github.com/eliottcassidy2000/math/commit/037a869e76ce0dfd5e67470ae37fccb0b881a38b). In the d-regular tree, d>=3, let D=d-1. Jacobi matrix on radius R>=1 has edges sqrt(d),sqrt(D),...,sqrt(D). Its characteristic determinant at x=2sqrt(D)cos(theta) is
 D^((R+1)/2) [U_(R+1)(cos theta)-U_(R-1)(cos theta)/D],
by the first-edge recurrence; U_m is the second Chebyshev polynomial. Its largest eigenvalue corresponds to smallest positive theta, in (0,pi/2), and equivalently
 (R+1)theta + arctan((d/(d-2))*tan theta)=pi.
Indeed multiply by sin(theta) and expand sin((R+2)theta)-sin(R theta)/D. The phase is strictly increasing, giving the first root. For any target cut-cost c strictly between limiting cost d arccos(2sqrt(D)/d)/(2pi) and d/4, define theta0=arccos(d cos(2pi c/d)/(2sqrt(D))). The least integer radius for cost strictly below c is therefore the least R>=1 satisfying
 R>pi/theta0-1-arctan(d tan(theta0)/(d-2))/theta0.
At d3,c=1/6 RHS=34.678945502..., exact phase recovery of R35. For fixed d and R large, put H=R+1+d/(d-2). Expansion theta=pi/H+O(H^-4) gives
 lambda_R=2sqrt(D)-sqrt(D)pi²/H²+O(H^-4).
Cut gap over limiting value = d sqrt(D) pi/[2(d-2)H²]+O(H^-4). Thus the root degree creates a literal effective-radius shift, not arbitrary fitted scaling. Scope radial linear Gaussian only.
Roots: [subcubic Catalan support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cubic-tree-logarithmic-support.md), [spectral balanced-clock compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md), [Gaussian rank traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md). 

## Multi-power exact surcharge when the marked commutator image is a line
Extend [Shannon's marked class-two subgroup price](https://github.com/eliottcassidy2000/math/commit/ca983114da99715f612c42b5abfbb840595f6d39), odd p. Allow central quotient of dimension t, with commutator image lying in one fixed line, so regard B as a scalar alternating form. Let R=rad B dimension s, symplectic quotient dimension 2r. The power map P:V->F_p^t can have arbitrary rank. Set K=ker P, a=rank(P restricted to R), and let Kbar be image of K in V/R, codimension b=rank(P)-a. In the symplectic quotient put H=Kbar^perp, dim H=b, and h=dim(H intersect H^perp). Precisely
 maximal dim W = s+r-a-(b-h)/2;
 minimum orbit surcharge relative to the power-free case = p^(a+(b-h)/2).
Proof: K intersect R has dimension s-a, and rad(B|K) has dimension s-a+h. The induced alternating rank is 2r-b-h; maximal isotropic dimension is dim K minus half that rank. Notice the second term is half the symplectic rank on H: many independent power marks on the quotient can cost zero if their named normal directions are isotropic, whereas a paired restriction costs one. The scalar power law is b<=1 and h=b, recovering exactly the original radical surcharge.

Moreover every maximal W must contain rad(B|K); Lagrangian choices in its quotient of dimension 2u=2r-b-h number prod_{j=1}^u(p^j+1) (count flags or recursively count pairs of lines in Lagrangians). Each has p^(t dim W) subgroup lifts by Shannon's complement torsor. This counts minimum-orbit subgroups with fixed center intersection exactly. Fully vector-valued commutator forms with image dimension>1 need a different simultaneous isotropy condition; no ordinary Aut tower reduction claimed.
Roots: [anisotropic transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anisotropic-transport-saturates-periods.md), [adaptive symplectic rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md), [marked cocharacter central gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinant-central-gluing-parity-vs-marked-cocharacter.md).
