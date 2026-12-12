# The seven-center quartic slice with middle square 3 has no rational parameter

Hadamard's [seven-center example](https://github.com/eliottcassidy2000/math/commit/d33e6a71aeb9693251f1b69c4e9ab2af52a2f858) has two real solutions with squared centers 0,1,3,v. Neither solution is rational. In fact there is no rational v distinct from 0,1,3 satisfying the quartic inverse test on this slice, and thus no rational-center realization of these examples, regardless of the choice of radii.

Substitute the four inverse-squared derivative values into the third divided difference on 0,1,3,v. The equation, multiplied by 864v^3, is
```
-32 + 27v^3/(v-1)^3 - v^3/(v-3)^3 + 216/[(v-1)^3(v-3)^3] = 0.
```
Its numerator N(v) has two forced factors (v-1)(v-3), from the inseparable bookkeeping at colliding nodes before clearing denominators. They must be stripped before looking for roots. The degree-four quotient F has leading coefficient -6, and its values at 1 and 3 are 162 and -270, obtained by differentiation. The full affine table for F at residues 0 through 10 mod 11 is
```
4, 8, 9, 5, 4, 2, 5, 7, 1, 1, 9.
```
There is no zero, and -6 is nonzero mod 11, so the binary homogenization also has no zero at infinity. Any rational root would give a primitive integer pair whose reduction was a projective zero mod 11, a contradiction.

More generally, replace 3 by t. After stripping (v-1)(v-t), the numerator is obtained from
```
-4(t-1)^3(v-1)^3(v-t)^3
+ t^3 v^3(v-t)^3
- v^3(v-1)^3
+ t^3(t-1)^3.
```
The projective root test mod 11 likewise excludes t congruent to 3,4,7,8,10 for rational t integral at 11. It leaves other branches open. This is a rational-center obstruction in the symmetric seven-center family, not a general obstruction to rational-radius trades or to nonsymmetric grids.
