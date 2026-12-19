# Two individually surjective Pollock congruences are not jointly surjective

Use the same center a and same shifted fifth index c for the two solid laws. Let T and O denote three times the tetrahedral and octahedral targets respectively. In the zero-norm congruence chart:
```
T=28a³−4a+(c³−c)/2,   O=112a³+8a+2c³+c.
```
The individual targets are covered by the [one-law fifth-slot theorem](https://github.com/eliottcassidy2000/math/blob/5e6ea8e9eb65bd5af3ef30d1e25b6f3d1caea906/research/euler-pollock-unit-singleton-all-prime-lifts.md). The paired targets are different: for each p≥5 their exact image counts are
```
p=7: 21 of 49; p=19: 181 of 361;
otherwise: (p−1)(2p+χ_p(−3))/3 + 1 + (p−1)/gcd(3,p−1).
```
The CRT multiplies the displayed local counts when the same pair of indices may be chosen freely modulo the product.

## Proof

The difference O−4T is 3(8a+c), even before imposing zero norm. Thus prescribe w=(O−4T)/3 and eliminate c=w−8a. The first target is
```
G_w(a)=−228a³+96w a²−12w²a+(w³−w)/2.
```
At 19 and w=0 it is constant; at 19 and w≠0 it is a nonconstant quadratic, with image size 10. Else put a=t+8w/57 to obtain a constant plus
```
−228t³+(28/19)w²t.
```
This is a pure cube if w=0 or p=7. All other slices have the standard nondegenerate depressed-cubic count. For completeness, for f(t)=t³+B t and B≠0, the ordered off-diagonal collision pairs are the points on x²+xy+y²=−B excluding D diagonal points, where D is the number of roots of 3x²+B. The conic has p−χ_p(−3) points: diagonalize and use the split product or the quadratic field norm. The fibers of size two are precisely the D critical-value fibers (their critical values are distinct). Writing n₃ for the number of size-three fibers gives 2D+6n₃=p−χ_p(−3)−D. The image size is p−D−2n₃=(2p+χ_p(−3))/3.

## Exact higher-digit obstruction at 7

Fix w in the 7-adic integers and subtract G_w(8w/57) from the first target; call this discrepancy z. When h=v₇(w)<∞, the two terms of the depressed cubic have distinct valuations 3k and k+2h+1 at k=v₇(t). Hence the attainable nonzero discrepancies are exactly:
* valuations 3k for 0≤k≤h, with the leading unit of z/7^(3k) a nonzero cube times −228 modulo 7;
* all valuations at least 3h+2, with any leading unit.

Indeed, on substituting t=7^k u and dividing by the smaller power, the first range reduces to a unit cubic on nonzero u, the second to a unit linear map; each eligible unit root lifts since the derivative is a unit. Zero is attained at t=0. If w=0, only zero and the pure cube valuations with the same leading-unit rule survive. In particular when w is a unit and the prescribed first target agrees with the critical value modulo 7, the second digit is forced: a discrepancy of valuation exactly one cannot lift.

These are two-target congruences in one chart with a shared center and singleton. They are not obstructions for either individual Pollock conjecture. The identity for O−4T also holds with nonzero Q, but the fiber counts above are for Q vanishing at the precision of the test.
