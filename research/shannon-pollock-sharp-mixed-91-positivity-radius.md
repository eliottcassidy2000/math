# Sharp mixed-91 positivity radius in the split-center Pollock chart

Starting point: [the mixed 7-by-13 factor transfer](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md). Let a>0 be an integer and Q=x²+3y²>0 with x,y integral of the same parity. Suppose 91 divides Q. There is always a representative with |x|<a and |y|<3a if
[
 Q<(27+121/32041)a^2.
]
The endpoint is sharp. This improves the mixed-prime guarantee, not the repeated-7 guarantee and not the global Pollock bound. The four shifted indices a±x,3a±y retain their first and third sums, hence their tetrahedral and octahedral totals.

## Two-sided angular certificate

On the Eisenstein angle circle of length 60°, use one transferable split factor at 7 and one at 13. Their four allocations have consecutive gaps d,e−d,d,60°−d−e, where d=2 atan(1/(3√3)), e=2 atan(√3/7). In particular the longest gap is d, and the two shorter gaps form a matching on the four allocations. Write g=60°−d−e and h=e−d, with h<g. Directly,
[
(cos g,sin g)=(179,19sqrt3)/182,qquad
(cos h,sin h)=(181,11sqrt3)/182 .
]

Put r=Q/a². Below r=27 the ordinary nearest-vertical argument suffices. At or above 27 the allowed distance from vertical is the *open band* (β,α), where β=acos(√(27/r)) and α=asin(1/√r). The closest allocation has distance at most d/2, strictly less than α for r<28. If it lies at distance at most β, take its partner in the short-gap matching. The partner has distance at least h−β and at most g+β by the triangle inequalities on the angle circle.

For r below the asserted endpoint both h>2β and g+β<α. To see this, take t=11/179. At r*=27+t², the vertical-boundary point in a=1 units is (t,3√3) in the ordinary Euclidean coordinates of the hexagonal lattice. Its angle from vertical is β*=atan(t/(3√3)). Applying the gap g outward makes the horizontal coordinate t cos g+3√3 sin g=1 exactly. As g+β* is acute, g+β*=α*. Below r* the lower endpoint decreases and the upper increases. Also tan(2β*)<1/30<tan h, by substitution, with both angles acute, so h>2β throughout. Thus a partner always clears both strict cuts. The same argument is a transferable observation rule: when the nearest representative fails a lower cut, use a matching of alternate representatives, not a denser estimate of nearest distance.

## Exact endpoint certificate

For a=179 the norm is Q=865228, attained by (11,537). This is divisible by 91, and Q=27·179²+121. The complete nonnegative same-parity norm shell is
```
(11,537) (179,527) (335,501) (424,478) (505,451) (584,418)
(701,353) (800,274) (811,263) (880,174) (919,83) (929,27)
```
Only the first point has x<179, and its y is exactly 537. The second touches x=179; neither is strict. To replay with integer arithmetic only:
```js
const a=179,Q=27*a*a+121;
let shell=[];
for(let x=0;x*x<=Q;x++)
  for(let y=x%2;x*x+3*y*y<=Q;y+=2)
    if(x*x+3*y*y===Q)shell.push([x,y]);
if(Q%91||shell.length!==12||shell.some(([x,y])=>x<a&&y<3*a))
  throw Error("bad certificate");
```

Archive connections: the atlas's distinct-prime coherence card separates order of transfers from inequality over real directions. The two short gaps supply a disjoint alternate for each of the four allocation states, unlike a one-sided angular read. The endpoint's two named failures are complementary, like the marked-edge/port observability tests in the Petersen work; the exact norm is the common read, not the positivity certificate. No group or lattice analogy is used in place of the angular inequalities.
