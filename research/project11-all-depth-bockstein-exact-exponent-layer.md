# Higher lift obstructions detect every exact exponent of the ordinary defect

[Euler's coordinate-free middle overlap](https://github.com/eliottcassidy2000/math/blob/6b5af1cd7a48320e701ae822a847c4e5f44ac3f5/research/euler-project11-coordinate-free-middle-overlap.md) extends through every precision. The output is not just the decreasing list of p-power thicknesses: at every exact exponent it retains a Laurent module, which can have hidden torsion even when that exponent never occurs in local Smith form.

Write R for the p-adic completion of Z_p[T,T^(-1)], R_j=R/p^j, and A=P^t for a square matrix of nonzero determinant, with an input lattice V and output lattice W. Let k be the largest p-local Smith exponent. In the notation of the [finite-precision duality theorem](https://github.com/eliottcassidy2000/math/blob/94c59cc47f6b3ed1db6c1e3f8ced0cd3419b81c8/research/project11-derived-matrix-cokernel-injective-dual.md), the actual cokernel C of P(F) is dual to K=ker(A mod p^k) into the injective R_k-module E_k. Assume k>0.

## Successive corrections in the same marked lattices

For r≥0 let V_r={v∈V: Av∈p^rW}. Let L_r be its image in V/pV and B_r the image of p^(−r)A V_r in W/pW. Thus B_0=im(A mod p), and B_(r−1)⊂B_r because multiplication by p sends V_(r−1) into V_r. For r≥1,
```
β_r:L_r → B_r/B_(r−1),  [v] ↦ [p^(−r)Av mod p]
```
is onto and has kernel L_(r+1). Indeed two representatives of the same class differ by p w with w∈V_(r−1). If the class of the divided image is zero, subtract just such a correction to put the divided image in pW, without changing the input mod p. At r=1 this is Euler's connecting map with its codomain restricted to its image. These maps are natural under changes of either marked frame. There is no localization of operators.

## Duality for the exact-r layer

For an R_k-module M write M[p^j] for its elements killed by p^j. For 1≤r≤k set
```
U_r(C) = C[p^r]/(C[p^(r−1)] + p C[p^(r+1)]).
```
For a cyclic p-power summand this quotients out precisely those summands of exponent different from r. In our possibly infinite-dimensional C the expression still makes sense and has a canonical R_1-action. Its exact read is
```
U_r(C) ≅ Hom_(R_1)(L_r/L_(r+1),E_1)
       ≅ Hom_(R_1)(B_r/B_(r−1),E_1).
```

To see this, use annihilators in the pairing between K and C. C[p^r] annihilates p^rK. The summands in the denominator annihilate p^(r−1)K and p^rK+K[p], respectively. For the second assertion a functional vanishing on p^rK+K[p] factors through the map x↦px into K/p^(r+1)K and extends from its image by injectivity. The sum of two annihilator submodules is the annihilator of their intersection: a functional vanishing on the intersection can be split by extending its prescribed restrictions on the sum of the two primal submodules. Finally restriction to that intersection is onto by the same injectivity. Consequently U_r(C) is the dual of
```
(p^(r−1)K∩K[p])/(p^rK∩K[p]).
```
Under p^(k−1)V/p^kV≅V/pV, the numerator is exactly L_r: a k-level kernel vector x satisfying p^(r−1)x∈K[p] has p^r x=0, hence x=p^(k−r)v and Av∈p^rW; the converse uses the same formula. For r<k the denominator is L_(r+1); for r=k it is zero, and so is actual L_(k+1). Indeed L_(k+1) is a torsion-free submodule of the free R_1 input and localizes to zero by Smith form over the truncated DVR. The R_k dual of the resulting exponent-p quotient is exactly its R_1 dual into E_1.

## The phenomenon can persist through every lower depth

For any m≥2 take A=pI+hN_m, where N_m is the unit superdiagonal and h is primitive with nonunit nonzero residue in R_1. Local exponents are (0,…,0,m), since the upper-right (m−1)-minor is h^(m−1) and the determinant is p^m. Nevertheless for 1≤r≤m,
```
L_r = h̄^(r−1) R_1 e_1,
U_r(C) ≅ ker h(F) on E_1 for r<m, and U_m(C) ≅ E_1.
```
For necessity, from the first r−1 equations p x_i+h x_(i+1)=0 mod p^r deduce successively x_i=p^(i−1)y_i and y_i≡−h y_(i+1) mod p. Cancellation by h at finite precision is valid since its residue is a nonzero element of the Laurent domain. For sufficiency put x_i=p^(i−1)(−h)^(r−i)u for i≤r, and x_i=0 for i>r; every equation vanishes mod p^r, and x_1=(−h)^(r−1)u. The endpoint L_(m+1)=0 follows above. For h=T−1 the lower exact-exponent modes are nonzero, witnessed by a constant on one ray. Diagonal (1,…,1,p^m) instead has no lower modes at all.

A geometric transfer requires the actual lattices V_r and named maps modulo p at every depth. This establishes the readout once such a two-term integral presentation is given; it does not construct it for Witt or geometric gluing.
