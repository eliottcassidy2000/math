# The plane (5,5) Cayley–Bacharach support is also impossible

The [25-point ordinary-support cutoff](https://github.com/eliottcassidy2000/math/blob/21b926362745bc28b963a1e3eaf4a6adbbcf3c1a/research/hodge-eight-plane-cayley-bacharach-thirty.md) exhausts the degree-four carrier range of Picoco. The next familiar CB(7) pattern is the reduced complete intersection of two plane quintics (25 points). This precise pattern also cannot occur as quartic points of an isolated ordinary degree-seven section of a smooth sextic fourfold. No classification of all 25-point CB(7) supports is being assumed.

Let P be the plane, G,H its two quintics, and Γ their reduced complete intersection. Their gradients in P are independent at every point of Γ. The ideal of Γ is (G,H). Let F be the sextic equation and D the section equation.

## A useful contained-curve cap

If an integral plane curve C of degree d lies inside X, denote by M the number of these quartic points smooth on C. For M>11d/3, the degree-seven section vanishes on C (4M>7d). Its first normal derivative, pulled back to the normalization of C, is a homomorphism N_(C/X)→O_C(7) with zeros of order at least three at the M smooth points. If nonzero, its image has degree at most 7d−3M. The ambient curve normal bundle is O_C(d)⊕O_C(1)^3 and its normal map to O_C(6) is surjective by smoothness of X, so the pulled-back N_(C/X) has degree d(d−3). The determinant of a rank-two kernel has degree at most d²+d from the ambient wedge-square embedding. The image degree is thus at least −4d, a contradiction. So both the section and its first derivative vanish on C, making Y nonisolated singular along C. Consequently any such component carries at most 11d/3 smooth quartic points.

## If P is not contained in X

The plane sextic F|P=A G+B H for linear forms A,B. If A,B are linearly independent, the differential at a point of Γ is A dG+B dH. Hence at most one point in Γ is singular on F|P=0. The other at least 24 each lie smoothly on a unique reduced integral component, with total component degree at most six. Were all the component counts within the contained-curve caps, there could be at most (11/3)·6=22 such points. Thus one curve makes the singular locus nonisolated.

If A and B are dependent, F|P=L J with J a quintic in the defining pencil. At most five points of Γ lie on L: use Bézout with a pencil member that does not contain L, which exists since the pencil has no fixed component. The at least twenty points outside L each lie smoothly on a unique reduced component of J, since dJ≠0 at the base points by gradient independence. The total available cap is at most (11/3)·5<20. Again one curve forces nonisolation. These cases require no global smoothness or reducedness of the plane sextic.

## If P is contained in X

The section restricts to a degree-seven plane polynomial in (G,H), hence D|P=QG+RH for quadrics Q,R. At each marked point this plane restriction has fourth-order vanishing. Its differential at the point is Q dG+R dH, so Q,R vanish at all 25 points. No nonzero quadric belongs to the complete-intersection ideal, hence D|P=0. Write D=Σ L_i D_i and F=Σ L_i F_i using the three linear equations L_i of P; D_i,F_i have degrees six and five. The gradient wedge dD∧dF along P is represented by the three minors D_i F_j−D_j F_i of degree eleven.

At the marked points these minors vanish to order at least three on P: locally on the smooth ambient space take F as one coordinate, differentiate the fourth-order section modulo F, and wedge with dF. A generic member of the quintic pencil is smooth by Bertini outside its base locus and by gradient independence at every base point; hence it is integral. Each minor restricted to any such member has degree 55 but vanishes there at the 25 points to total order ≥75, so vanishes identically. Infinitely many members force each minor to vanish identically on P. Therefore dD is proportional to dF everywhere on P (dF never vanishes there), making P part of the singular locus of Y. Contradiction.

Thus the next plane complete-intersection pattern fails too. The next certificate either needs a 25-point dependence not of this pattern, more points, or different types of singularities. The proof works for every smooth sextic fourfold with the stated point and degree conditions, not merely the specific eight-plane equation.
