# Infinite exact unit-shift repairs in all four blocked tetrahedral cube classes

For each r in {2,11,16,25} mod 27 there are infinitely many m≡r for which m³ is a sum of five distinct positive tetrahedral values F(j)=(j³−j)/6 with shifted indices summing to 5m and one index fixed at m+d, where d=±1 is the permitted direction d≡m mod 3. This extends the [class-25 affine-axis case](https://github.com/eliottcassidy2000/math/commit/de978b7a70b3d70dd563f03ce2fedeecb70ac1f8). The four classes are [locally blocked for the zero shift](https://github.com/eliottcassidy2000/math/commit/16cc5a42ee232b610388d19b2aa22ee5420da546). Infinitely many in each class does not mean all roots in that class.

Set a=4m−d, and let U,V,W be integral Hadamard axes, E=V−W and D=V+W. Keep the singleton m+d and use quartet indices
`(a+U+D)/4,(a+U−D)/4,(a−U+E)/4,(a−U−E)/4.`
The [shifted cubic identity](https://github.com/eliottcassidy2000/math/commit/dcf699ba838c93f4513180e6a5a2b641ff3351cd) becomes
`6(a+U)D²=a³+3da²+23a−39d−12aU²−6(a−U)E²`.
Take U=um+d and E=em+2d. This is one affine axis and one affine **difference** of the two other axes, not two fixed affine axes. The right side vanishes at m=0, while a+U=(4+u)m. Dividing by m leaves
```
6(4+u)D² = [64−48u²−6(4−u)e²]m²
          +12d[u²+e²−8u−2(4−u)e]m −64+48(u+e).
```
Thus any seed with root n and coordinates U₀,E₀,D₀ can be used to set u=(U₀−d)/n and e=(E₀−2d)/n. For these seeds the resulting conics have positive nonsquare Pell discriminant. The 52, 65 and 205 packets come from [Paley’s scan](https://github.com/eliottcassidy2000/math/commit/a1beb03fe6271399c858ad01f751d170236c3065); the class-2 seed at 1082 was found by the same quadratic last-pair reconstruction.

| r | n | d | U₀ | E₀ | D₀ | ordered shifted indices |
|---|---:|---:|---:|---:|---:|---|
|2|1082|−1|1067|90|820|793,838,1081,1144,1554|
|11|65|−1|65|36|38|40,58,64,72,91|
|16|205|1|199|144|118|119,191,206,225,284|
|25|52|1|53|2|36|38,39,53,56,74|

Write the integer conic LD²=A m²+B m+C. The coefficient and nonsquare checks are:

| r | L | A | B | C | AL nonresidue |
|---|---:|---:|---:|---:|---:|
|2|1184480007|677040364|3528142320|−496386976|3 mod 5|
|11|2066025|576116|8436480|878800|6 mod 7|
|16|64172175|22587148|−271830000|33620000|5 mod 7|
|25|15|8|−42|−8|10 mod 11|

Put X=2Am+B and Y=2D, so X²−AL·Y²=B²−4AC. From each positive seed (X,Y), take a positive integral Pell unit for AL and raise it to the order of its norm-one matrix modulo 864An. It has finite order modulo this number because its determinant is one. All iterates preserve X and Y modulo 864An, hence m mod 108n and D mod 4. This keeps m mod 27 fixed and all quartet indices integral: U and E retain their residues mod 4 since the coefficients u,e have denominators dividing n. Both X and Y strictly grow, so the roots are infinite.

For r=2,11,16 the rational parameters satisfy 0<|e|<u<4−|e| and 0<A/L<u², by substitution of the table. Hence the limiting quartet slopes are ordered into two distinct positive values below 1 and two distinct values above 1, separated from the singleton slope 1. All indices are thus distinct and positive after a finite prefix. In class 25 the two lower slopes coincide but the indices differ by 1; the [explicit family](https://github.com/eliottcassidy2000/math/commit/de978b7a70b3d70dd563f03ce2fedeecb70ac1f8) is distinct and positive from the seed. This proof respects the homogeneous denominator obstruction: U/(4m−d) is not fixed.
