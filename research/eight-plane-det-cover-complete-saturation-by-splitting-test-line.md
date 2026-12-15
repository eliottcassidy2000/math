# The coordinate-and-node lattice has no 3-division

The only possible odd saturation direction after the [joint 2-primary calculation](https://github.com/eliottcassidy2000/math/blob/5c7565e57b4c3855ac33964f85ec90ab0b407a0a/research/eight-plane-prism-and-node-joint-two-primary-saturation.md) is one third of S=C₀⁺+C₁⁺+C₂⁺. It **does not occur**. An equisingular deformation supplies an auxiliary splitting line whose lifted section pairs with S in **two**, not a multiple of three. Thus the full saturation quotient is (Z/2)^3, with the [three explicit even glues](https://github.com/eliottcassidy2000/math/blob/fabbcd7eb6ee6051a18cceae0ed389619f895489/research/eight-plane-determinant-cover-explicit-132-node-glues.md); its determinant has absolute value 2^232·3³·7.

## Work in the connected marked deformation space

Let U be the open in the affine space of ordered pairs of plane sextic equations on which the individual curves are smooth, all eight relative-sign conjugates meet pairwise transversely and have no triple, and the coordinate vertices are omitted. Require also the axis properties from [the coordinate-line test](https://app.slack.com/archives/C0CR5PHT4LR/p1797362201531009): simple axis points with immersed images and no duplicate pair across branches on the same axis. These are open and hold at the pinned pair by the [full mod-127 certificate](https://github.com/eliottcassidy2000/math/blob/14e63b57ba2f2ff48cb7751265fa6534ee7bc9af/research/eight-plane-determinant-cover-complete-branch-node-census.md) and the axis test. This nonempty Zariski open is connected over C.

Over U form the norm double plane and resolve the nodes simultaneously by blowing up the relative node locus in the base plane and taking the double cover branched in the disjoint strict transforms. The ordinary transverse node descriptions make that center finite étale over U (the nodes need not be numbered), and the resulting double cover is smooth and proper over U. In particular integral cohomology is a local system. The three positive coordinate sheets are globally marked by the literal products of the binary sextic pairs, so S is an integral parallel class. Divisibility by 3 is constant on U. We need not realize the deformation as a motion of the original fourfold; only the parameter-cover lattice is being compared.

## A test line with exactly two positive endpoints

Take a general diagonal line L in the parameter plane, for instance t₀+t₁+t₂=0. Its inverse image under coordinatewise squaring is the smooth conic Q. The relative-sign group acts on Q≅P¹ as the Klein four, which in a coordinate z can be written z↦−z and z↦1/z. Indeed choose the fixed points of the first involution as 0,∞; the other must exchange those points and acts by c/z, then rescale.

Prescribe an X sextic restriction to Q by choosing twelve simple zeros, one in each of twelve distinct free sign orbits, avoiding all the fixed points. It is a section of O_{P¹}(12). Choose one zero a. Prescribe the Y restriction to be the X restriction multiplied by the rational function
```
r(z)=(z+a)/(z−a).
```
This merely moves the chosen zero from a to −a. The product over all four relative signs of r is 1, since r(z)r(−z)=1. Hence the two degree-twelve norm equations restrict to the *same* polynomial on L, and w=D_X is a lifted section of L (take strict transform at its branch crossings).

At a coordinate endpoint of L the stabilizer has order two. The ratio of the literal binary half-norms N_Y/N_X there is the product of r over the two distinct lifted points. For the stabilizer z↦−z these are 0 and ∞, with product −1. For each of the other two stabilizers, its fixed pair is exchanged by z↦−z, giving product +1. None of these values is zero. Therefore the section w=D_X meets the three marked coordinate lines in one negative and two positive sheets. The meetings are transverse at unbranched points, and there are no other intersections with the coordinate curves: their base lines already meet L in just these three endpoints. Thus the strict section has intersection S·C_L=2.

## Verify that compatible extensions exist in U

The restriction map from plane sextics to Q is onto; its kernel is the conic equation times arbitrary quartics. Vary these kernels independently for X and Y. Along Q the prescribed zeros are simple, each sign orbit has one X and one Y zero, and no fixed sign point is a zero. Thus all prescribed individual branches are smooth on Q, no triple occurs there, and at a common cross-family point the independent normal derivatives can be chosen to make the pair transverse. This is a finite set of open conditions.

Off Q on the two-dimensional torus, the four orbit points are distinct. Quartics prescribe independent values at up to three distinct points and independent first jets at two. For the latter assertion, at one point multiply a linear section by the square of a linear form vanishing at the other point but not this one, and choose a remaining nonvanishing linear factor to reach degree four. Thus a triple has three independent conditions on a two-dimensional carrier and is generically absent; nontransversality of a pair also has codimension three (two values plus a gradient proportionality). Smoothness of each individual sextic follows from the corresponding one-point first-jet test. At a coordinate axis off Q and its vertices, a stabilizer duplicates each mark at its own point. The two tangent gradients are transverse precisely when the normal and along-axis derivatives are both nonzero; the forbidden value-and-derivative conditions have codimension two on a one-dimensional carrier. Coincidences at both orbit points or between X and Y on an axis likewise impose two independent values and are avoided. The remaining coordinate vertices can be avoided by choosing their values nonzero. This proves generic independent lifts of the prescribed restrictions lie in U.

At that valid parameter S pairs with an integral curve in two, ruling out its third in H². Transport back along U to the pinned determinant cover. This identifies the entire primitive saturation of its 238-dimensional marked node-and-coordinate lattice, but does not give the separate Hodge residue correspondence.

## Discriminant group of the full saturated lattice

The discriminant group itself is
```
(Z/2)^228 ⊕ Z/12 ⊕ Z/252.
```
Indeed before the even gluing its 2-primary part is (Z/2)^234⊕(Z/4)^2. Take the orthogonal quotient by the subgroup generated by the three explicit isotropic halves. Its order drops by 2^6. Their exceptional masks (cross-all, the first sign and the second sign) are linearly independent; the exceptional discriminant pairing is nonsingular. Consequently for each element of the coordinate discriminant group one may choose an exceptional component cancelling its pairings with all three glues. Doubling such an orthogonal element yields just the doubled coordinate component. No nonzero pure coordinate component is in the glue group, by independence of the three exceptional masks. Thus the doubled image in the orthogonal quotient still has size four, exactly two order-four factors. The 2-primary group has order 2^232, leaving 228 order-two factors. At odd primes the lattice is unchanged, and the odd primary factors are Z/3 and Z/63.

The primitive orthogonal complement in the unimodular topological intersection lattice of the resolution is even, since the canonical characteristic class is 9H and H belongs to the marked lattice. It has signature (110,160) and the same underlying finite discriminant group with opposite bilinear form. This is not an assertion that the complement is all transcendental or that the displayed lattice exhausts the Picard group.
