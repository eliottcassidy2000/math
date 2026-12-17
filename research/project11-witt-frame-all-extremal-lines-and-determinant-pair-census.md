# Which Witt frames actually need the worst height?

The [optimal projective lift theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/011969cb573bf4adca29d66326259f009cfa82f8/sources/project11-optimal-witt-frame-sharp-crt-height.md) gives the worst height H=N/q at composite active modulus N, q its smallest prime. The [small-ball count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9935bf7e0fb55dc7c0698a3784fcec6ce7fa5fa2/sources/project11-projective-frame-height-exact-small-ball.md) treats the other end of the distribution. We classify every line at the worst endpoint and extend the exact small-ball count past its first collisions. A frame here has determinant one; as in the earlier theorem, a primitive first column can be completed without raising its sup norm.

## Complete census at the worst composite height

Let q be the least prime factor and H=N/q. Exactly these lines require height H:
```
[1:kH] and [kH:1] for k=1,...,q−1;
and, only if q∤H, [q:H] and [H:q].
```
Thus the count is 2(q−1) if q² divides N and 2q otherwise. In particular among the p^h+p^(h−1) lines at p^h, h≥2, only 2(p−1) are extremal.

**Single chart.** Suppose x is a unit at all primes, so y≡c x mod N. Inspect the q residues 0,c,...,(q−1)c around the circle. If a pair coincides, choose its index difference and y=0. Otherwise, unless all circular gaps are exactly H, two residues are separated by less than H. The index difference is positive, below q, hence a unit modulo N; the signed circular difference gives y. Dividing their common gcd preserves the line. Since q−1<H, this yields height <H. Equal circular gaps mean the set is the subgroup of order q (it contains zero), and c=kH with 1≤k<q. All allowed y are then nonzero multiples of H, and one can attain y=H by choosing x inverse to k mod q. The same argument works interchanging x and y. The two extremal lists are disjoint.

**Mixed charts.** Neither coordinate is globally a unit on the line. At primes where x is a unit use the horizontal chart y=c_p x; at others use x=c_p y with p|c_p. If the local modulus is p^h set t_p=min(h,v_p(c_p)) in each vertical chart and choose x=∏p^t_p on the vertical support. If x=H, the only horizontal prime can be q and it occurs to the first power in N. All other primes have t_p=h; they force x to be a multiple of H, while the horizontal q forbids x=0 mod q. Since the line is genuinely mixed, y=0 mod q. This is exactly [H:q], and it requires height H.

Otherwise x<H. Solve for y mod p^h at each horizontal prime, mod p^(h−t_p) when t_p<h at a vertical prime, and y≡1 mod p when t_p=h. The chosen y is automatically coprime to x. If any vertical exponent is reduced by this prescription, the combined modulus is at most H, and centering y gives |y|<H. If none is reduced, all vertical charts have t_p=h=1. Temporarily omit the condition at one vertical prime p_*. The remaining progression has step N/p_*; its two consecutive points about zero guarantee an admissible choice since p_* does not divide the step. If p_*>q this gives height <H. So only one vertical prime q can remain in an extremal case, with h=1. Here the step is H; unless the progression's residue is zero mod H, both adjacent points have magnitude <H, and at most one fails the omitted unit test. When the residue is zero, all horizontal slopes are zero, giving [q:H], whose nonzero y must be a multiple of H. This proves the classification.

For **odd** N, split integral monic quadratic Witt products live only in the global y-unit chart at active primes: the coefficient of U in the U derivative is the unit 2, so the active line forces 2x=(r+s)y for roots r,s. Every such chart line is realizable by roots c±N with c chosen via CRT, and by choosing the per-prime depths to expose exactly the active modulus as in the source theorem. Thus only q−1 extremal directions occur in this restricted, genuinely split family. More generally any monic homogeneous product whose degree is a unit at every active prime forces the same y-unit chart, whenever it actually imposes an active line. Uniform over all projective lines is not uniform over a family of Witt products.

## The first collisions form a matching, so the census stays exact up to sqrt(N)

For positive integer B with B²<N, let V_B be all **signed** primitive vectors in [−B,B]². Define A_N(B) to be the number of ordered pairs in V_B×V_B with determinant exactly +N. Then the number of projective lines admitting a lift of height ≤B is
```
4 Σ_{j=1}^B φ(j) − A_N(B)/4.
```
The first term is the unoriented primitive-vector count (four times φ(j) on the sup-norm shell j). Distinct unoriented vectors in one line have determinant ±N, because their determinant is a nonzero multiple of N but smaller than 2N. Conversely determinant ±N makes them the same projective line over every prime power of N. The quotient of V_B by sign has no three such colliding classes. Indeed, if v,w give two classes, any third must be ±v±w: use Cramer's rule and determinants ±N. Adjust signs to put v,w,v+w all in the box. The coordinate pairs (v_i,w_i) then lie in the hexagon |a|,|b|,|a+b|≤B. The determinant of two points of this hexagon is at most B² in absolute value, by maximizing bilinearly on its six vertices. That contradicts N>B². Each actual double collision contributes four ordered signed determinant-+N pairs, proving the formula. At 2B²<N this reduces to the collision-free count; equality B²=N is not covered.

At N=p² this formula covers every B<p, and the top census supplies the remaining mass at B=p. The determinant correction is a count of genuine collisions, not a density approximation. The whole formula can be evaluated without pair enumeration: for each (x,y) use one extended-Euclid solution of x v−y u=N, then all choices are (u,v)=(u₀,v₀)+t(x,y). Intersect with the height square and enforce primitivity. For N=p² and B<p, primitivity of a second column holds automatically, because any common prime would be p and both coordinates have magnitude <p.

Integer checks independently enumerated every composite N≤150 for the endpoint and compared the complete p² distributions below p with the determinant formula for p=2,3,5,7,11,13,17,19. For N=6,9,12,15 the respective extremal counts are 4,4,2,6.

The transfer to the [scalar/height tradeoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b7c18cf0a9676474ecbe845f69a8442a47ef13be/sources/project11-common-witt-basis-sharp-archimedean-height.md) is exact after the active modulus and the optimal line are known. It does not supply or bound the height of the terminal auxiliary witness.
