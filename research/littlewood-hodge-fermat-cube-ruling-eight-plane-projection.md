# The Dwork sextic projector on the marked eight-plane packet

The [eight-plane instance](https://github.com/eliottcassidy2000/math/blob/fb86ca64ed1050a9c99442444cf325dfb7b8cfbb/research/hodge-eight-plane-exact-q5-plane-census.md) is not itself asserted to lie in the Dwork pencil. But it reduces to the Fermat sextic at 5, and its eight named planes reduce to a particularly simple packet on that fiber. Here is its exact image under the diagonal invariant primitive projector: **only the product-of-three-signs coordinate survives**, with projected Gram matrix ss^T/6. The missing rational directions and the integral divisibility are different questions.

## The two new sources and the comparison

[Zheng, Example 1.1 and the elementary-modification construction](https://hexagonmath.org/pdf/2612.04681v1), gives the rank-five invariant primitive part of the Dwork sextic and a codimension-ten volume cycle on the fifth power. The construction uses alternation of modifications and is not a construction of eight individual marked plane classes. The [Mumford-fourfold manuscript](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/main/papers/mumford-fourfolds.tex) builds a split rational realization through a normalized exterior cube of an auxiliary sixfold and keeps the three tensor-factor contractions separate, producing two exceptional directions modulo divisor products on the square. Here we test the same methodological distinction as in the [marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): a correspondence can detect a rational summand without preserving all the named inputs or resolving its integral saturation.

## Cube map and the one surviving sign

On X: sum x_i^6=0, the map f:[x_i] -> [x_i^3] lands on the smooth four-dimensional quadric Q: sum u_i^2=0. It is finite of degree 3^5=243, seen on the all-nonzero chart by independent cube-root choices modulo a common scalar. Let alpha and beta be the two plane ruling classes on Q. Their intersection matrix is diagonal(1,1), and alpha+beta=h_Q². For example, the middle quadric pairing follows by intersecting representative planes from the two components of its maximal-isotropic Grassmannian, and self-pairing follows from the degree-two normal sequence. Put D=f*(alpha-beta) and h=h_X. Then
```
D.h^2 = 0,       D.D = 486,       f*(alpha+beta) = 9 h^2.
```
The diagonal group G=ker(sum:(Z/6)^6 -> Z/6)/diagonal acts on Q through an even number of coordinate sign changes. This preserves each ruling, so D is invariant. At the complex Fermat fiber the invariant primitive Hodge types each have dimension one: in the Fermat Jacobian ring the invariant residue monomials have all six exponents equal, with exponent 0 through 4. In particular the invariant (2,2) line is spanned by the nonzero class D. Over the reduction at 5 the same calculation can be used by transporting the special-fiber classes and G by smooth proper base change for rational l-adic cohomology (l distinct from 5), rather than by speaking of Hodge types in finite characteristic.

Each standard matching plane P maps onto a plane in one of the two rulings with degree 3²=9. Therefore the projection formula gives P.D=+9 or -9. For the eight specified planes Y_i=epsilon_i i X_i with epsilon_i=±1, cubing replaces each coefficient by its cube, and changing one sign changes the ruling. Labeling the first ruling once and for all, s(P)=epsilon_0 epsilon_1 epsilon_2 up to one common sign. The primitive invariant projection of P is s(P)D/54. In particular:
- four marked planes go to each sign, and the projected Gram is s s^T / 6;
- summing the eight planes with weights s gives invariant primitive class (4/27)D of square 32/3;
- all seven Walsh coordinates other than the product sign are forgotten by this projection. In the original full eight-plane Gram the same signed vector has square 288: an individual Walsh row uses one self-pairing 21, three line intersections -4, three point intersections 1 and one disjoint entry. Thus the projection forgets marked pairing data even in the surviving sign direction.

The eight-plane reduction argument transports this *special-fiber observation*, not a Dwork group action on the unrelated characteristic-zero instance. The marked (3,1) residue problem is not a consequence of either the sign read or the fifth-power volume cycle.

## The missing non-plane dual test gives exact saturation

Plane pairings alone leave an apparent factor of 1, 3 or 9 in D, since every standard matching plane pairs to ±9. The missing input is the integral Pham cycle. Here is an explicit way to transfer it along the same cube map, using [Degtyarev–Shimada, §2 and Pham's Theorem 2.1](https://home.hiroshima-u.ac.jp/ichiro-shimada/preprints/ComplexFermat/DegtyarevShimada.pdf#page=6).

In the affine chart x_0=1, write the Pham simplex for degree d as (eta_d t_1^(1/d),...,eta_d t_5^(1/d)), with t_j≥0, sum t_j=1 and eta_d=exp(pi i/d). Applying the product of (1 minus the inverse coordinate rotation) to this simplex gives the oriented four-cycle S_d. Cubing takes the degree-six simplex to the degree-two simplex with **the same barycentric parameters** and sends each coordinate rotation by a primitive sixth root to rotation by -1. Thus it sends S_6 to S_2, up to the choice of overall orientation. The quadric primitive homology is generated by alpha-beta under Poincare duality, and S_2 is a generator by the Pham theorem (its affine group-ring module for d=2 is Z and surjects onto the primitive lattice). Thus D evaluates to ±2 on S_6. Together with ±9 on a matching plane this gives gcd 1: **D is primitive**. In particular the projected class D/54 has exact denominator 54 in integral cohomology.

The same test computes the whole ruling pullback. In middle homology identify the quadric ruling lattice with Z². The image of f_* is contained in {(a,b):9 divides a+b}, since f*h_Q²=9h_X². It contains (9,0) from one matching plane and (1,-1) from S_6, which already generate this index-nine sublattice. The Smith factors are therefore 1,9. Duality gives a cyclic saturation quotient Z/9 for f*H^4(Q,Z), with **saturated basis h², f*alpha**. Indeed f*(alpha+beta)=9h² and the image has exactly the index just computed. The saturated Gram matrix is
```
6    27
27  243
```
The rational orthogonal splitting into the hyperplane-square and primitive ruling lines is not an integral direct sum: Zh² + ZD has index two in this saturated lattice, since D=2f*alpha-9h². In particular the 3-primary cokernel of the two pulled-back ruling generators and the residual order-two gluing of the orthogonal splitting are genuinely different phenomena.

These are integral cohomology statements for the smooth complex Fermat fiber. No l-adic integral descent at the bad primes, saturation of a larger cycle inventory, or integral Hodge claim for the fixed eight-plane instance is inferred.
