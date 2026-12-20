# All scalar unit profiles can coincide while the ordinary modules differ

[Euler's scalar test](https://github.com/eliottcassidy2000/math/blob/2465e8e76eeec634ea59057efd2e580e2f5601ff/research/euler-project11-skip-specialization-unit-modes.md) leaves a natural question: can two skips give the same profile at *every* unit and nonetheless produce nonisomorphic ordinary recurrence modules? Yes. The exact separator is a jet, not a further choice of unit.

Write z=T−1. For a≥2, use the three-site marked presentation
```
A_g = [[p,z^a,g],[0,p,z^a],[0,0,p]],    M_g=coker A_g.
```
Let C_g be the ordinary ray cokernel of A_g^t(F). If the residue of g has z-order b with 1≤b<a, then C_g has the same p-local exponents, marked lift submodules and individual scalar profiles as g=0, but the smallest q for which p C_g[(F−1)^q] is nonzero is exactly b+1. At b≥a (including ḡ=0) the skip can instead be removed by an integral change of presentation. Thus this family gives exact hidden orders, not just a collision in a chosen presentation.

## Why the scalar reads agree

The [skip-link filtration](https://github.com/eliottcassidy2000/math/blob/e61f98691dd17b78f14e6a87a74f810f69e908be/research/project11-skip-links-invisible-to-all-marked-lift-stages.md) gives L_1=R_1e_1, L_2=z^aR_1e_1 and L_3=z^(2a)R_1e_1; none depends on g. For any p-adic unit u with u≠1 mod p, the adjacent link is a unit and so is the upper-right two-row minor modulo p, giving (0,0,3). For u≡1 mod p and b≥1, every entry is divisible by p. After removing p the triangular matrix has diagonal 1, so the exponents are (1,1,1), exactly as g=0. No estimate on the order of u−1 is needed.

## The jet and its exact size

Put S_q=Z_p[z]/z^q. For 1≤q≤a, setting z^q=0 in M_g gives three generators with relations
```
p e_1=0,     p e_2=0,     p e_3=−g e_1.
```
Here e_1 spans a copy of S_q/p: in any relation producing only a first coordinate, comparison in the third coordinate forces the third column multiplier to vanish, and then the second coordinate forces the second multiplier to vanish (p is a nonzerodivisor in S_q). Therefore p(M_g/z^q M_g) is precisely the ideal (ḡ) of F_p[z]/z^q. It is zero for q≤b and is isomorphic to R_1/(z^(q−b)) for q>b.

By [ordinary duality](https://github.com/eliottcassidy2000/math/blob/94c59cc47f6b3ed1db6c1e3f8ced0cd3419b81c8/research/project11-derived-matrix-cokernel-injective-dual.md), C_g is Hom_(R_3)(M_g,E_3). Its z^q-annihilator is the dual of M_g/z^q M_g. Multiplication by p on that dual gives the dual of the p-image: restrict functionals to the p-image and extend them back by injectivity. Consequently
```
p C_g[(F−1)^q] ≅ E_1[(F−1)^(q−b)]   when b<q≤a,
```
and is zero for q≤b. This is q−b independent F_p coordinates per named ray by the unit-ended recurrence. The expression uses multiplication by p *after* taking the named jet. In particular for a=3 the skips z and z² have the identical scalar reads but are distinguished at jet order 2, even without coordinate markings on C: the R-module property is intrinsic.

## When the apparent difference is only a gauge

If b≥a then g=pv+z^a w in the completed Laurent ring. Subtract v times column 1 from column 3 to remove pv. For the remaining term, conjugation by I+wE_12 adds w z^a E_13 to the zero-skip presentation, since [E_12,E_23]=E_13 and the next term vanishes. Thus it removes the remaining skip on taking the inverse. In particular the positive powers from the adjacent-T−1 example (a=1) really are equivalent; their scalar collision alone could not prove that. For a≥2 the range 1≤b<a gives precisely the demonstrated distinct first-jet detection orders.

This is a finite integral passage through a named thickened mode in an ordinary Laurent presentation. It supplies a comparison test for possible geometric constructions; it is not an identification with a Witt or geometric realization.
