# Prime-power rulings through a marked flag: the Heron discriminant is an exact readout

The [four-flag Heron obstruction](https://github.com/eliottcassidy2000/math/blob/fb93c13b27b8eb1223f94202c4d9c544940ee5ba/research/scalar-angular-four-flag-quadric-heron-obstruction.md) separates cycle gluing from smoothness, and the [weighted-cycle test](https://github.com/eliottcassidy2000/math/blob/4b88032742187ebfd567cff2e2d00e87cd4be464/research/scalar-angular-tangent-prime-power-weighted-cycle-lifts.md) separates low-precision comparison from exact lifts. Once the scalar form is glued, a second question is which totally isotropic **lines through the marked point** actually lift. Here a line over Z/p^h means a rank-two free direct summand, not a set of points with a possibly nonprimitive direction.

Fix an odd prime p, precision h, and a hollow symmetric 4-by-4 Gram matrix S in a marked basis, with all six off-diagonal entries units. Put X=s12 s34, U=s13 s24/X, V=s14 s23/X, and
```text
D=(V−1−U)^2−4U = det(S)/X² .
```
Then the number of isotropic lines through **any one of the four marked points** equals the number of solutions of z²=D in Z/p^h. In particular:
```text
D=0 mod p^h:                                   p^floor(h/2)
v_p(D)=2t<h with square leading unit:           2p^t
any other D:                                   0.
```

## Reduce through the flag, not only through the determinant-zero locus

The marked vector e_i and a second marked vector e_j span an integral hyperbolic plane: both have square zero and their pairing is a unit, so one can first scale e_j to make that pairing one. Split it off orthogonally. Every principal three-by-three minor in the original marked basis is twice a product of units, so the residual binary form has rank at least one mod p. Since p is odd, it diagonalizes as <u,v> with u a unit: choose a vector with unit square, then clear the other pairing.

In the quotient e_i^perp/e_i, an isotropic line through the flag is exactly a primitive isotropic direction in that binary form. Its second coordinate is a unit (otherwise its first would be a unit and its square could not vanish mod p), so the direction has a unique presentation (z,1) with z²=−v/u. Conversely any such direction lifts to a rank-two direct summand containing e_i. The determinant of the full Gram form in this split basis is −uv, changed from det(S) only by the square of a basis determinant. Thus −v/u and D differ by a unit square, preserving all root counts. A valuation 2t<h requires z=p^t times a unit root, with two roots modulo p^(h−2t) and p^t lifts of each in the original coordinate. If D=0 the only requirement is z divisible by p^ceil(h/2). This also explains why a nonsingular quadric can have no line through a marked isotropic point (its unit discriminant may be nonsquare).

For a singular reduction which becomes nonsingular over Q_p, the first failure or split of the ruling is controlled by the valuation of D. If it has even valuation 2t and square leading unit, the two genuine p-adic lines agree through precision t and separate at t+1 in the normalized coordinate. The extra finite solutions need not persist through all higher precisions.

## Exactly one line on average above each singular residue chart

Condition on any particular symmetric residue chart with D=0 mod p. At that residue, V−1−U is a unit (its square equals 4U). Consequently the derivative with respect to V is a unit, and for fixed other entries, varying the V lift gives a bijection onto the allowed lifts D∈p(Z/p^h), by digit-by-digit lifting. Equivalently one can vary just the symmetric off-diagonal entry s14 while keeping all other entries fixed. Hence D is uniform in p(Z/p^h) under uniform lifts of the rank-three chart, and the exact mean number of lines through the flag is **1** at every h: exactly p^(h−1) values of z have z² in p(Z/p^h), and there are p^(h−1) possible D. For example p=3,h=3 above a singular chart gives 0 lines for seven of the nine discriminant lifts, 3 lines for one, and 6 lines for one.

Unconditionally on a uniformly chosen unit symmetric chart, the mean is ((p−2)/(p−1))² at every h. The field-level counts in the [Heron census](https://github.com/eliottcassidy2000/math/blob/fb93c13b27b8eb1223f94202c4d9c544940ee5ba/research/scalar-angular-four-flag-quadric-heron-obstruction.md) assign 2 lines to each of the (p−2)(p−3)/2 nonsingular square ratios, zero to nonsquare ratios, and expected one to each of the p−2 singular ratios. Over Z_p itself, the probability of two genuinely infinite line branches above a fixed singular chart is 1/(2(p+1)): sum the even positive valuation probabilities, and take half of the leading units. So the finite mean of one is not a claim that one line usually persists.

## The corresponding one-entry determinant repair in any rank

For a hollow symmetric matrix of any rank r with off-diagonals units, a corank-one reduction mod p has adjugate a nonzero scalar multiple of ww^T for a radical vector w. Such w has at least two nonzero coordinates (a one-coordinate vector cannot be radical when its off-diagonal column entries are units). Differentiating the determinant in the symmetric off-diagonal coordinate between those two indices gives twice a nonzero adjugate entry. Thus varying a single marked symmetric edge lifts the determinant bijectively on its full residue class. The first r−1 Smith factors are units; the prescribed determinant valuation is the only possible nonunit factor. This is a one-entry repair, not a way to keep *all* original tangent flags fixed: changing the symmetric edge changes the two associated covectors.

Checked the ratio and root census exhaustively for p=3,5,7 through h=3. These are scalar quadric line lifts, not an integral model of the Lean projective object.
