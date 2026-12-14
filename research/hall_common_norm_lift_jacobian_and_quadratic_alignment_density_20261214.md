# The aligned Hall cover has a non-CM factor and exact quadratic local density

For the [same-norm-point fiber product](https://github.com/eliottcassidy2000/math/blob/51035a57a3e6f11726ffad9c5612cddf51518ff4/research/hall_common_marked_quartic_lift_all_rational_places_20261214.md), write its smooth model as the function field of
```
r²+1=3k²,   w²=−3r⁴−3r²−1.
```
Its Jacobian is isogenous over Q to the product of the two j=0 Hall elliptic curves and one new non-CM elliptic curve:
```
y²=x³+1,    y²=x³−27,    y²=x³+6x+7.
```
For an imaginary quadratic field, the aligned cover is everywhere locally soluble **iff 2 ramifies and 3 and 19 are inert**. In particular its density by negative squarefree radicand is 19/160, not the 1/2 density for [the two separate local lifts](https://github.com/eliottcassidy2000/math/blob/153c1b94558cb64625b8d2d32c6ede7f1550e886/research/hall_norm_conic_imaginary_quadratic_false_lift_density_20261214.md). No global solubility for the aligned cover is implied.

## Three genus-one character quotients

Put z=r² and f(z)=−3z²−3z−1. Over the z-line the three independent square roots are of z, (z+1)/3 and f(z). The five geometric branch locations are 0, −1, the two roots of f, and infinity (where the first two contribute the same ramification index two). Riemann–Hurwitz gives genus three. The seven quadratic quotients are the products of nonempty selections of the radicals. Exactly the quotients of z f, (z+1)f/3 and z(z+1) f/3 have genus one; the others have genus zero. The nonzero differentials pulled back from these three quotients have distinct sign-group characters and span the genus-three differentials. The sum of pullback maps of Jacobians therefore gives an isogeny.

For the first quotient use x=−1−3z and multiply the ordinate by 3 to get y²=x³+1. For the second put z=−z'−1 and use f(−z'−1)=f(z'); it is the (−3)-twist of the first, since −1/3 has the same squareclass. For the third given t²=z(z+1)f(z)/3, set x=−3/z−4 and y=9t/z². The result is y²=x³+6x+7, whose j-invariant is 2048/3, not integral and hence not CM.

## Good finite primes other than 3

At every p>3 the distinct branch locus has good tame reduction. The isogeny or the independent quadratic character sums give the exact count N_p=Σ_i #E_i(F_p)−2(p+1). The small-prime check is:
```
p       5   7  11  13  17  19  23  29  31
N_p     4  16   8  12  20   0  32  36  48
```
These counts follow by summing 1+χ_p(x³+a_i x+b_i) over each affine x, then adding the point at infinity. The genus-three Hasse bound gives positivity for p≥37. Thus over any extension of Q_p with p>3 the only obstruction is p=19 and residue degree one: if the residue field is F_19 there is no smooth proper reduction point to lift or specialize to, while for every larger residue degree at 19 the Hasse bound gives a point. The [exact local test at 3](https://github.com/eliottcassidy2000/math/blob/88a862d2b641cbec9f99c4f86abdb94dd330c76c/research/hall_paired_quartic_common_norm_point_at_three_20261214.md) means that a quadratic field must be inert at 3.

## At 2: every ramified quadratic extension works, the unramified one does not

Work first in the unramified quadratic extension. If r is a nonunit integral element, then F(r)=−3r⁴−3r²−1 is −1 modulo 4, not square: an unramified square with residue one in F_4 is one modulo 4. If r is a unit with residue one, r²+1 has valuation one and cannot equal 3k². Otherwise its unit residue is a primitive cube root, with lift ζ satisfying ζ²+ζ+1=0. Write r=ζ+2t; then F(r)≡F(ζ)=2 mod 4 because the derivative is even, again nonsquare. If r is nonintegral, put u=1/r and k'=k/r. The conic equation gives 1+u²=3k'², and the normalized ordinate square condition is
```
−3−3u²−u⁴ = −9k'²(1+u⁴/(9k'²)).
```
Here k' is a unit and the factor in parentheses is a square since u is divisible by 2; this would require −1 square, impossible. Infinity likewise requires both 3 and −3 square. Thus there is no point in the unramified quadratic extension or in Q_2 itself.

For the six ramified quadratic squareclasses use the following witnesses. In the table d is the radicand, and k_0,w_0 are initial square roots modulo 32 of (r²+1)/3 and F(r), respectively. All listed derivatives 2k_0,2w_0 have v_2 at most two, so mod-32 accuracy gives actual roots by Hensel. The first row is exact and does not require a nonzero derivative for k.
```
 d     r                 k_0           w_0
−1     sqrt(−1)          0             sqrt(−1)
 2     3+2sqrt(2)        2+sqrt(2)     1+10sqrt(2)
−2     3                 3sqrt(−2)      7
 3     sqrt(3)           2sqrt(3)       3sqrt(3)
 6     1                 3sqrt(6)       5
−6     1+2sqrt(−6)       2+3sqrt(−6)    3+10sqrt(−6)
```
Each congruence may be checked in Z_2[sqrt(d)] using d and inverse 11 for 3 modulo 32. At d=−1 the point has k=0 but lies on the smooth cover; it can be perturbed, if needed, to avoid exceptional fibers.

## Independence of the three quadratic conditions

Among negative squarefree d, ramification at 2 has probability 2/3: d even has proportion 1/3, and half of the odd radicands are 3 mod 4. Inertness at an odd prime p has proportion p/[2(p+1)] because the p-divisible squarefree share is 1/(p+1) and the remaining reduced classes are equidistributed. Thus the shares at 3 and 19 are 3/8 and 19/40. The fixed conditions on d at 2,3,19 are independent by the squarefree Möbius formula and CRT. Multiplying yields 19/160. Relative to norm-soluble imaginary quadratic fields, whose share is 5/8, only 19/100 pass the everywhere-local aligned test. The arithmetic cost of the common norm point is therefore strictly greater than solving the two independent local lift problems.
