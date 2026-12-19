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

## Exact higher-digit image at 19

For unit w, the derivative of G_w is linear and nonconstant modulo 19, so its unique critical residue lifts to a critical point a₀ in the 19-adic integers. Put B=G_w''(a₀)/2, a unit, and A=−228, divisible by 19. Then G_w(a₀+t)−G_w(a₀)=Bt²(1+(A/B)t). The factor in parentheses has a unique square root congruent to one. The map t ↦ t sqrt(1+(A/B)t) is a bijection on the 19-adic integers: the square root is congruent to one and changes by a multiple of 19(t₁−t₂) when t changes from t₁ to t₂, by factoring the difference of squares. Thus this map preserves exact distances and induces a permutation at every finite depth. The discrepancy from the critical value is exactly B times a square, including at finite precision.

For h=v₁₉(w)≥1 finite, instead subtract G_w(0). At k=v₁₉(a)<h−1 the cubic is strictly dominant. The attainable discrepancies there have valuation 1+3k and leading unit a nonzero cube times −12, and all those units lift. In the complementary range write a=19^(h−1)t and w=19^h u. The entire discrepancy is 19^(3h−2) times
```
−12t³ +96u t² −228u²t.
```
Its reduction is a genuine cubic with two distinct simple critical points in the field and distinct critical values. Every image residue has a regular preimage: at a double root the remaining root is simple. Consequently every higher digit lifts once the leading reduced target belongs to this cubic's image (13 residues modulo 19). There are no discrepancies between those two ranges. Finally if w=0 the whole image is −228 times the cubes.

### Limiting paired density at 19

Write p=19. Unit w has probability 1−1/p, and the square image in that slice has Haar measure p/(2(p+1)). For v_p(w)=h≥1 the conditional measure is
```
(p−1)/(3p²) · sum_(0≤k≤h−2) p^(−3k) + (13/p) p^(−(3h−2)).
```
Average over h with weights (1−1/p)p^(−h). Swapping the sum in the first term and summing the two geometric series gives total joint Haar measure
```
(p−1)/(2(p+1)) + (p−1)(13+1/3)/(p^4−1) = 4907/10860.
```
This is also the limit of the normalized finite paired image sizes: inverse images of these finite images are decreasing compact neighborhoods of the 19-adic image. It differs from the first-digit density 181/361.
