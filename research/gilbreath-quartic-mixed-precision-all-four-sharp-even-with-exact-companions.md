# All four mixed 3-adic read precisions are individually sharp

This extends [Euler’s mixed veto](https://github.com/eliottcassidy2000/math/blob/c340f2488799b2f56aac0487b8b303584591a4f4/research/gilbreath-opposite-quartic-mixed-precision-veto.md) for primitive opposite alternating stencils, terminal depth k≥2. Its sufficient uniform-in-the-other-data precision vector is
```
(k+1, 2k+1, 3k+1, 3k)
```
for the linear through quartic residuals F_j=3(a^j+u^j−b^j−v^j)+c^j+w^j. We show **every coordinate is necessary even if the other three residuals are exactly zero over Z₃**. Thus there is no trading arbitrarily deeper digits of those three for the missing digit of the fourth. For any finite test the following local witnesses can be lifted to opposite strict real stencil chambers by adding larger multiples of the tested power, without changing their answers; their exact equalities are 3-adic, not claims of exact rational collisions.

## Linear digit: exactly k

Let c=w=3^k, b=1, x=a−1=3^(4k−3)y, D=u−v=3^k d. Solve the second residual exactly by
```
S=u+v=3^(k−1)s,  ds=−2−3^(2k−2)y(2+x).
```
Use units d≡1 mod 3 and set u,v=(S±D)/2. The normalized functions F₃/3^(3k) and F₄/3^(4k−2) are integral analytic functions of d,y in this chart. Modulo 3 they are
```
2+1/d,   y+2/d².
```
For the cubic use 3D(3S²+D²)/4; the unit contribution is too deep and the terminal contribution is 2. For the quartic use 3DS(S²+D²)/2, while the unit-pair term contributes y and the terminal term is too deep. The residues d=y=1 solve both and the Jacobian is triangular with diagonal −1 and 1 there. Multivariate Hensel thus makes F₃,F₄ exactly zero, while F₂ was zero by construction. F₁=3(x+D)+2·3^k has valuation precisely k. This is a lift of Euler’s finite linear witness to exact companion equations.

## Quadratic digit: exactly 2k

Set c=3^k,w=−c, a=1,u=−1, b a 3-adic root near 1 of b⁴=1+c⁴/3, and v=−b. The root exists by the unit derivative 4 at b=1. Odd moments cancel identically, and the fourth equation is exact by definition. The quadratic residual is 6(1−b²)+2c². The first term has valuation 4k because b^4−1 has valuation 4k−1 and b²+1 is a unit. Thus v₃(F₂)=2k, as required.

## Cubic digit: exactly 3k

The [terminal-seam lifting theorem](https://github.com/eliottcassidy2000/math/blob/92e0ea24da50f8f6a717781d0993ff98b99cb4e0/research/gilbreath-last-quartic-digit-fiber-and-cubic-syndrome.md) gives this directly: choose admissible c,w. Keep its forced cubic digit and independently lift the other three to zero at every depth.

## Quartic digit: exactly 3k−1

Let c=3^k,w=2c, b=1, x=a−1=3^(3k−2)y. Write
```
D=u−v=−(c+w)/3−x,
S=u+v=[−(c²+w²)/3−x(2+x)]/D.
```
This solves F₁=F₂=0 exactly. For all y, D has valuation k and S has valuation k−1. At x=0 the normalized F₃/3^(3k) has residue 2 (the explicit terminal seam with u=3^(k−1),v=4·3^(k−1)). Changing y changes the unit contribution to this digit by y. The nonunit cubic cannot change at that digit: D moves at valuation at least 3k−2 and S at valuation at least 2k−2, both too deep in 3D(3S²+D²)/4. Hence the normalized integral function is 2+y modulo 3. Hensel gives y≡1 making F₃ exactly zero. The quartic unit term is now 3((1+x)^4−1) of valuation 3k−1, while its nonunit term has valuation 4k−2≥3k and its terminal term at least 4k. Therefore v₃(F₄)=3k−1.

The diagonal derivatives used in both lifts arise from integral restricted rational functions with denominators units after the displayed powers have been divided out. Thus applying Hensel is not inference from counts of residues or from a numerical extrapolation.

Archive transfers: [marked-lattice precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) supplied the keep-one-frame division, [the mixed observation residual](https://github.com/eliottcassidy2000/math/commit/5c5dd57ee0ed3839c9c83787d6f70175eb86c21a) suggested conditioning on the exact companion coordinates, and the [finite-log chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f122e1d045a6adaf640e588a48fef64a2a191096/sources/project11-hole-flow-antiderivative-and-root-budget.md) is the separate example of rank with the budget kept as a named coordinate. These are local comparison results, not a Gilbreath or terminal arithmetic proof.

## At terminal depth one only two reads are required

If k=1, the mixed problem degenerates: the quadratic and quartic residuals alone, each read modulo 27, veto every primitive candidate. Neither linear nor cubic information is needed. Indeed the quadratic congruence forces v₃(Δ₂)=1. In particular, the two pairs have equal numbers of units mod 3: the count difference lies between −2 and 2 and equals Δ₂ mod 3. For a unit x one has x⁴≡2x²−1 mod 9, while for a nonunit both powers vanish modulo 9. Equal unit counts imply Δ₄≡2Δ₂ mod 9, impossible when the quartic residual vanishes mod 27. Each of these two precisions is sharp even if the other equation is exact: the fourth-root construction in the quadratic section works unchanged at k=1; for the reverse take c=3,w=6,a=b=u=1,v=4, for which F₂=0 and F₄=612 has valuation 2. Strict residue representatives exist by the same large-offset lifts.
