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

## Integral loss not resolved by plane pairings

In the free integral middle lattice of the complex Fermat fiber let k be the divisibility of D as a vector. The pairing P.D=±9 forces k to divide 9. Hence only a 3-primary ambiguity remains: k is 1, 3 or 9. Every standard matching plane has pairing ±9, so even testing all 15*6³=3,240 of those planes (and h², which pairs to zero) cannot distinguish these candidate divisibilities by pairing. The rational projection D/54 has exact integral denominator 54/k. This denominator is an ordinary integral-cohomology statement on the complex Fermat fiber; no l-adic integral descent at the bad primes or integral Hodge claim for the fixed eight-plane instance is inferred.

A concrete next test is to compute D in an independently unimodular marking of the Fermat middle lattice, or find non-plane dual test classes whose pairing distinguishes the three possibilities. That tests integral scale, not rational algebraicity of the already constructed line.
