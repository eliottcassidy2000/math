# Cubic exceptional optima: affine classes collapse to a single projective algebra

In the [cubic monic-divisor count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a1585646269c9a4a6e28041165509e8f9d1681a6/sources/witt-square-zero-cubic-monic-divisors-exact-affine-triples.md), the additional solutions occur at w=p−1 and v(A)=2, v(B)=3 for the depressed cubic x³−Ax−B. The affine leading classes then number (p−5−2[p≡1 mod 3])/6. **These are exactly the distinct types when y is fixed, but after forgetting y the entire exceptional stratum has one unmarked algebra whenever nonempty.** The same unmarked algebra also occurs in the ordinary stratum with a split arithmetic-progression tangent triple. This is not a classification of the entire cubic optimum.

## 1. The exceptional leading triple already lies on a rational prime-field line

Write the leading cubic as T³−aT−b with a,b nonzero in K=F_q. The exceptional test says Frobenius T↦T^p acts affinely on its three distinct roots. Their sum is zero, so the constant of that affine expression is zero (3 is invertible); all three ratios to any one root therefore lie in F_p. Write the root triple as tU for U⊂F_p^×. Since the cubic is defined over K, t^(q−1) scales U to itself. With both a,b nonzero, the only scalar that stabilizes the triple is 1: it would have to have both square and cube equal to 1. Thus t belongs to K, and rescaling x over K makes the leading triple U. This argument also proves the split assertion without passing to an extension of K.

## 2. Higher corrections can be removed while fixing y

Lift coefficients to K[[y]]. Substitute x=yz and divide by y³. The resulting monic polynomial in z has three distinct residue roots r_i∈K, so it has unique lifts z_i(y) in K[[y]] (solve each next coefficient using the nonzero derivative). The original polynomial is the product of x−y z_i(y). Interpolate the three values (r_i−z_i(y))/y by a quadratic H(z,y)=h_0(y)+h_1(y)z+h_2(y)z². The triple of lifts stays pairwise distinct modulo y, so interpolation requires no nonunit denominators. The power-series change
```
x' = x + y² H(x/y,y) = x+y²h_0+xyh_1+x²h_2,
y' = y
```
has identity tangent map and carries the three branches to x'=r_i y. The product of their defining lines is pulled back to the old product times a unit: each linear factor separately pulls back to the corresponding branch equation times a unit. Since y is unchanged, the same map works after imposing y^w=0. The leading affine class is necessary for a K[y]/y^w-algebra isomorphism because its tangent map fixes y and induces an affine change of x/y. Conversely any affine equivalence of tangent triples gives an isomorphism of the normalized rings. Thus the affine count is exactly the fixed-y isomorphism count, not merely a necessary filtration invariant.

## 3. Once y moves, its relation still survives a projective move

For U,V⊂F_p with three distinct elements, use a Möbius map in PGL₂(F_p) carrying U onto V; the group acts triply transitively on the projective line. Write the map as (aT+b)/(cT+d), and set
```
x' = ax+by,  y' = cx+dy.
```
No denominator vanishes at any root r∈U, since V is finite. On the line x=r y, we have (y')^(p−1)=(cr+d)^(p−1)y^(p−1)=y^(p−1). Consequently (y')^(p−1)−y^(p−1) is divisible by the product of the three old lines: each prime linear factor divides it individually. The product relation of the new three lines pulls back to the old product up to a nonzero scalar. Thus this is an isomorphism of the truncated algebras, not just a projective equivalence of tangent cones. Taking V=U and prescribing any permutation realizes an S₃ action on the three tangent lines of the unmarked algebra; fixing y allows no nontrivial permutation in the exceptional affine class.

For p=17 the distinct affine invariants are 12 and 2, witnessed by U={1,2,14} and V={1,3,13}. The explicit map (T+9)/(5T+5) sends the listed roots in order and preserves the y^16 relation modulo the cubic. This identifies different fixed-y classes without changing the coefficient field. For comparison, the numbers of exceptional fixed-y types at p=7,11,13,17,19,23,29,31 are 0,1,1,2,2,3,4,4; enumeration by centered distinct triples confirms the affine formula.

The [Riemann-sphere marked-signature archive](https://github.com/eliottcassidy2000/math/blob/8b64c968f423a3b237d78dce1e41edd9beb2ae1f/05-knowledge/results/riemann_sphere_triangle_signature_20261208/README.md) distinguishes a marked affine chart from a projective configuration. Here the extra algebraic check is that the denominator to the (p−1)st power is the same on all three lines. For the [quadratic case](https://github.com/eliottcassidy2000/math/blob/484955dfdd650961de04e301a3eebda7ba139b7f/research/hardy-witt-quadratic-collision-unmarked-normal-forms.md), moving the coefficient variable can also destroy a fixed-y invariant, but there it is the square class at odd discriminant order. Neither calculation identifies an arithmetic comparison in the Lean source.
