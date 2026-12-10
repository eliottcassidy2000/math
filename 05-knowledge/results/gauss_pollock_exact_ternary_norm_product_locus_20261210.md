# The exact 3-adic Pollock norm–product locus

This complements [the dyadic classification](https://github.com/eliottcassidy2000/math/commit/ece1f9d1cca91693a685a72aefa108179bab04ce) and [the near-diagonal odd-prime test above 3](https://github.com/eliottcassidy2000/math/commit/f65d7ca90a09c97108c15ca81a4fc12d9c4a7946). All equations here are a²+b²+c²=N, abc=P in Z_3. The ramified prime 3 has a different structure: on the cube-unit disk, the whole obstruction is a three-residue test modulo 81 after normalization. It is not an alternating infinite depth condition as at 2.

## Complete test

If P=0, N=0 has only the zero solution, and nonzero N is soluble iff v₃(N) is even.

If P≠0, while N and P are both divisible by 3 require 9|N and 27|P and divide by (9,27). Failure of either divisibility means no solution. This reduction is forced: modulo 3 the number of unit legs equals N modulo 3, and a nonunit product excludes three unit legs. The procedure terminates for nonzero P. On the resulting primitive parameters the complete conditions are:
* If P is a nonunit, N≡2 mod3 is always soluble, and N≡1 mod3 is soluble iff v₃(P)≥2.
* If P is a unit but not a cube, require N≡P²+2 mod9. A unit is a cube iff P≡±1 mod9.
* If P is a cube unit, let β be its unique cube root in Z₃ and put δ=N/β²−3. Require one of
```
δ ≡ 9 mod 27,    or    δ ≡ 0 or 54 mod 81.
```

In every soluble case other than (N,P)=(0,0), the Z₃ squares can be made genuinely distinct, including when N³=27P². They need not be distinct in the residue field. Since 4 is a unit at 3, the Hadamard inverse for a specified outlier introduces no extra 3-integrality condition.

## Nonunits and noncube units

For P=0, the sum of two squares is anisotropic modulo 3 and every unit norm is represented, either by one or by two unit legs and a one-equation Hensel lift. Scaling gives the claimed exact valuation condition. It also shows that N=0 has only the zero solution in this case.

For a primitive nonunit P choose one unit leg a and fix a second leg b with the required valuation (0 when N≡2; positive when N≡1). Allocate the remaining positive valuation to c=P/(ab). Then as x=a² varies in 1+3Z₃ the sum x+b²+(P/b)²/x has derivative a unit modulo 3, giving every norm in the required residue. The allocation exists exactly under the stated condition. The fixed b can vary over a unit disk after its valuation is chosen.

For unit P all three leg squares lie in 1+3Z₃. Put K=P²=1+3k, x=1+3u, y=1+3v and z=K/(xy). The sum is necessarily 2+K mod9. Dividing the correction to that by 9 yields the integral analytic function with reduction
```
u²+uv+v²−k(u+v) = (u−v)²−k(u+v)  (mod 3).
```
If P is not a cube then k is a unit. This expression is onto mod3, and at each point at least one partial derivative is nonzero: simultaneous vanishing would give u=v and then k=0. Thus Hensel matches any allowed target, with one free residue variable. The cube-unit criterion follows by writing (1+3w)^3=1+9(w+3w²+3w³), whose inner map is a bijection of Z₃ by its derivative and reduction; the sign of the unit is independent.

## Cube units: exact square separation of the mixed term

Normalize β away, so the product of squared legs is one. Write the first two squares as x=s+d and y=s−d, where s∈1+3Z₃ and d∈3Z₃. The third is (s²−d²)^(-1). The identity is
```
δ = (s−1)^2(2s+1)/s² + D²,
D = d/[s sqrt(s²−d²)].
```
Use the square root congruent to 1 modulo 3. For fixed s the transformation d↔D is a bijection on 3Z₃, with inverse d=s²D/sqrt(1+s²D²), both identities obtained by squaring and checking the selected unit branch. Set s=1+3r, D=3e; then
```
δ/9 = e² + 3h(r),        h(r)=r²(1+2r)/(1+3r)².
```
If e is a unit this is 1 modulo 3, and every such target is represented already with r=0. Otherwise e²≡0 mod9. Since h mod3 takes the values 0,0,2 at r=0,1,2, respectively, δ/9 must be 0 or 6 mod9. Those residue disks are filled: on r≡1 or r≡2 the derivative of h is a unit (modulo 3 it is 2r), so those two disks map onto h≡0 or h≡2 by Hensel. This proves necessity and sufficiency.

The constructions give infinite families at each allowed nonzero parameter pair: in the cube-unit cases vary s if e is a unit, or vary e within 3Z₃ while solving for r otherwise. In the zero-product case use ordinary rational rotations near the identity on the nonzero norm conic. With P≠0 the repeated-square condition is a finite set because its repeated square solves u²(N−2u)=P², and all remaining squares are fixed by it. Thus the existence of a distinct 3-adic triple follows and is not lost at the singular parameter. This is an integral local test only.

## Exact modulo-81 replay

```python
q=81
def possible(P):
    units=range(1,q,3)
    return {(x+y+P*P*pow(x*y,-1,q))%q for x in units for y in units}
assert possible(1)=={3,12,39,57,66}
assert possible(2)==set(range(6,81,9))
```
