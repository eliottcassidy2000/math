# The mixed 91 Pollock chart has sharp radius 27+(11/179)²

For the [split-center hexagonal chart](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), take a positive integer a and a represented norm Q=x²+3y² with x≡y (mod 2). The quartet is (a+x,a−x,3a+y,3a−y). Holding Q fixed preserves the first and third index moments, 8a and 56a³+6aQ, and hence preserves both exact figurate totals. When 91 divides Q, the sharp uniform strict positivity threshold is
```
Q < (27+(11/179)^2) a^2.
```
Here positivity means every shifted index is positive; neither distinct indices nor nonzero tetrahedral terms are promised. The repeated-7 branch has its separate counterexample already at 27.

## Inner and outer cut

The archived split-factor transfers for 7 and 13 give four directions modulo π/3, with cyclic gaps L,g,L,d where
```
L=2δ,  g=2(ε−δ),  d=π/3−2δ−2ε,
tan δ=1/(3√3),  tan ε=√3/7.
```
The largest gap is L as in the previous proof. In addition
```
cos g=181/182,  sin g=11√3/182,
cos d=179/182,  sin d=19√3/182.
```
Thus g<d. Every point in the four-direction pattern has at least one neighbor at distance g or d; this matters once the axis itself is forbidden.

For Q<27a² the previous nearest-direction argument applies. For Q≥27a² let t be the angle distance to the desired vertical direction, measured on the circle modulo π/3. The unit rotation placing the point at that nearest vertical direction gives |x|=√Q sin t, |y|=√(Q/3) cos t. Both strict cuts hold exactly when
```
α<t<β,   α=acos(3√3 a/√Q),   β=asin(a/√Q).
```
The nearest of the four points has t≤δ. As long as Q<28a², we have δ<β. If this nearest point falls in the forbidden inner interval t≤α, take its short-side neighbor instead. The new distance is at least g−α and at most d+α (in the small-angle range at issue there is no wraparound). It suffices to have 2α<g and d+α<β.

At the critical angle α*, the latter bound is equality. Since cos α=3√3 a/√Q, its equation and solution are
```
sin(d+α*)/cos α* = 1/(3√3),
tan α* = (1/(3√3)−sin d)/cos d = 11/(537√3).
```
Also tan(g/2)=1/(11√3)>tan α*. So for all α<α*, the short-side neighbor is strictly outside the inner cut and strictly inside the outer one. Translating back to Q gives 27 sec²α* = 27+(11/179)², which is below 28. The local repair is not a tighter nearest-direction estimate: it deliberately takes the next direction when the closest is too vertical.

## Exact equality classification

At equality the nearest-point argument can fail only at two packet translates modulo π/3. The nearest point must be at distance exactly α*, otherwise its short neighbor strictly passes. The short neighbor must be separated by d, not g, and the nearest point must lie on the side of the vertical direction that places this neighbor at distance d+α*. Only the two endpoints of the unique d-gap can play that role, and each specifies one orientation. This gives **at most two bad translates**, not an interval of bad directions.

Since 865228/179² is reduced, integral equality forces a=179m. If m has a split prime p≡1 mod 3, reserve the original factors 7 and 13 for the four-point packet. The two additional p-factors from m² give three consecutive allocations to translate that packet. This remains true when p equals 7 or 13: reserve one transfer coordinate and vary the other two allocations independently. All three translates are distinct modulo units: a nonzero power of the quotient of conjugate nonassociate prime factors cannot be a unit by unique factorization. At least one translate therefore passes. Conversely, if m has no split prime factor, every prime of m can be stripped from any same-parity solution. At an odd inert prime, the norm equation modulo p forces p to divide both coordinates (−3 is a nonsquare); at p=3 the same follows by using the norm modulo 9; at 2 use the parity calculation below. Stripping m reduces to the failed a=179 example. Thus **equality succeeds exactly when a/179 has a prime divisor 1 mod 3**.

## Sharp integer example

At a=179 take Q=865,228=91·9508. It is represented by (11,537) of the correct parity. The complete list of nonnegative integer representatives (before signs) is
```
(11,537), (179,527), (335,501), (424,478), (505,451), (584,418),
(701,353), (800,274), (811,263), (880,174), (919,83), (929,27).
```
All have the correct parity. Only the first has x<179, but its y equals 537; the next sits at x=179. Thus strict positivity fails exactly at equality. There is no rounding or density assumption in this sharpness example. It also gives equality failures at arbitrarily large a: use (a,Q)=(179·2^j,865228·4^j). For j≥1 the scaled norm is divisible by 8, so a same-parity pair cannot have both coordinates odd (odd squares give x²+3y²≡4 mod 8). Divide both coordinates by 2; the new pair still has equal parity because its norm is divisible by 4. Repeating reduces any putative positive quartet to the primitive counterexample.

```js
const a=179,Q=27*a*a+121,C=[];
if(Q!==865228||Q%91)throw Error("norm");
for(let x=0;x*x<=Q;x++){
  const m=Q-x*x,y=Math.floor(Math.sqrt(m/3));
  if(3*y*y===m&&(x-y)%2===0)C.push([x,y]);
}
if(String(C)!=="11,537,179,527,335,501,424,478,505,451,584,418,701,353,800,274,811,263,880,174,919,83,929,27")throw Error("representations");
if(C.some(([x,y])=>x<a&&y<3*a))throw Error("not sharp");
```

This gives the exact scale where one marked hexagonal chart ceases to guarantee positivity. It does not extend to an unconditional covering argument for either Pollock conjecture.
