# Finite free mixed-coordinate maps of curved charts

December 10, 2026. The [rational cutoff comparison](fermat_habiro_rational_coordinate_cutoff_rigidity_20261210.md) determines continuity by the two leading exponents and the cutoff scale. It also determines degree: every such continuous comparison is **finite free of rank AD**, even when both coordinates mix. More generally this holds for coordinate images in a common cone-bounded subfield much larger than the rational functions. The comparison is étale exactly when its log Jacobian determinant is nonzero. There are fully mixed examples of étale degree p². This is a statement about explicit curved models, not the actual Habiro chart.

## 1. The common cone field

Over k=F_p put
\[
K_{\mathrm{cone}}=\bigcup_{L\ge0}\operatorname{Frac} k[[u t^{-L},t]] .
\]
The union increases with L and embeds in each curved ring. To justify the fraction-field assertion, any nonzero series in one cone has a lex-first exponent: first minimize the u-exponent, then the t-exponent in that row. Factor out that monomial. The normalized series lies in a possibly wider cone: in the first row the residual t-exponents are nonnegative; at each higher row the original lower support bound only moved by a fixed constant, which can be absorbed into the slope since the u-difference is at least one. The resulting series has unit constant term and so has an inverse in its formal cone algebra. Thus, equivalently, elements of K_cone are the series supported in a translate of some cone C_L={(a,b):a≥0,b≥−La}. This is unambiguously a field inside the curved model; no minimal exponent is asserted for arbitrary curved series.

Let U,T in this field be nonzero and have leading exponents (A,B),(0,D) with A,D>0. Their normalized unit factors relative to their leading terms belong to one cone. The strengthened-cut estimate in the rational comparison works identically, so between comparable scales the prescription extends continuously. Conversely, that proof's leading-coefficient necessity applies verbatim to cone-bounded coordinates: continuity forces precisely the triangular positive shape and comparable scales.

## 2. An exact finite basis via a triangular operator

Let R be the source and S the target. Relative to the leading monomial map, the target has the basis u^i t^j with 0≤i<A and 0≤j<D: every exponent has a unique expression
\[
(Aa+i,\ Ba+Db+j)
\]
with the indicated residues. Admissibility of the resulting source sequences follows from the inverse triangular support estimate, including the bounded shifts by i,j. Leading scalars of U,T act only as nonzero coordinatewise multiples in k.

On each target monomial in this basis decomposition, define a k-linear operator Psi by multiplying it by the normalized unit tails of U^aT^b. Thus Psi converts the leading-monomial expansion into the proposed mixed-coordinate expansion. Let E=Psi−1. All shifts of E are nonzero points in C_L for a single L, independently of a,b,i,j, because those normalized factors and all their integer powers have constant term one. It is a continuous operator: a suitably stronger cut is absorbed into a given cut by addition of the whole cone, as in the rational comparison.

The degree \(\deg_L(h,k)=h+(k+Lh)\) is positive on nonzero lattice points of C_L and additive. Consequently E^n uses only shifts in the cone of degree at least n. For any fixed cut and any admissible input, all but finitely many input monomials are already in a stronger cut that absorbs all cone shifts into the given one. For those finitely many exceptions, each translated cone eventually enters the cut uniformly at large cone degree. It follows that E^n of the input tends to zero, and the same argument for open additive subgroups gives convergence of
\[
\Psi^{-1}=\sum_{n\ge0}(-E)^n.
\]
This inverse is continuous: for each target cut the same stronger source cut works for every term, so it also works for their sum. The geometric identities hold by continuity and completeness. This proves that the mixed-coordinate expansion is a bijection R^{AD}→S; by construction it is R-linear for the actual mixed coordinate map. In particular the target basis is still the indicated set of monomials, with no corrections to the basis needed. The inverse support argument also preserves the union of translated cones, so restricting gives the same finite field degree AD between the corresponding copies of K_cone.

## 3. Étaleness and a fully mixed wild-degree example

In characteristic p the chart has free basis u^i t^j, 0≤i,j<p, over its Frobenius image, by residue selection. Hence its algebraic differential module over k is free on dlog u,dlog t: every differential kills the Frobenius image and the two defining pth-power relations have zero differentials. The relative differentials for the comparison are the cokernel of dlog U,dlog T inside this two-generator module. Their log Jacobian lies in K_cone (the log derivations preserve cone support and the fractions). Therefore its determinant either is zero or is a unit in S. In the first case the differential cokernel is nonzero, as is seen after passage to any residue field. In the second case it vanishes. Finite free here is also finitely presented as an algebra, using its finite basis and multiplication constants, so the [flat unramified criterion](https://stacks.math.columbia.edu/tag/00US) proves the étale assertion.

For a fully mixed example take
\[
U=u^p(1+u+t),\qquad T=t^p(1+t+u^2).
\]
Their leading exponents are (p,0) and (0,p). Their ordinary Jacobian determinant is \(u^p t^p(1-2u)\), nonzero even for p=2, and the log determinant differs by units. Hence this is a finite étale map of rank p² on any one cutoff scale. In contrast, the leading monomial map of the same rank is purely inseparable. The rank AD in the theorem also shows that a continuous cone-coordinate comparison is an isomorphism precisely when A=D=1. No claim is made about arbitrary images lacking cone-bounded support.
