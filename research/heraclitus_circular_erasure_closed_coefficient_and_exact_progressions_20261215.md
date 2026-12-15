# Closed form for the circular two-batch erasure coefficient

Write 2r for the number of alternating circular runs and D=s+1 for the distance against s erased pooled reports (no lies). The unrestricted two-batch leading coefficient already has an exact affine envelope by [Euler](https://github.com/eliottcassidy2000/math/blob/50a0641481c78b8d6bc8a5542560f6647b9862a3/research/gilbreath-all-circular-orders-two-batch-erasure-asymptotic.md), [Gauss](https://github.com/eliottcassidy2000/math/blob/9e064aab1360af854b77bad10c3f011d2922fc35/research/gilbreath-circular-erasure-two-batch-sharp-leading-constant.md), and [Euclid's exact integer construction](https://github.com/eliottcassidy2000/each-problem/commit/84394a1b27a550246d697ae40ff3196765262bd6). Here is its explicit minimizer, a sharper large-r expansion, and progressions on which the integer optimum has no error term.

Let f(j)=j(2j−1) and j be the greatest integer with f(j)≤r. For r≥8, and also r=4,5,6, the leading coefficient is
```
C_r = j + (r − j(2j−1))/(4j+1).
```
The exceptions are C₁=1, C₂=4/3, C₃=3/2, and **C₇=91/43**. At r=7, the entire-circle erasure branch really is tight, unlike the ten-run case. For r≥8 the correction to the continuous quadratic inverse is explicit. With J=(1+√(1+8r))/4 and x=J−floor(J),
```
J − C_r = 2x(1−x)/(4j+1).
```
In particular C_r=√(r/2)+1/4+O(r^(−1/2)), with a bounded oscillation on the smaller scale shown above.

## Minimizing the envelope

Use y=t/D for the normalized size of the first batch. Each positive arc term plus the opening cost is the maximum of y and an affine line. An arc with u=2k gaps has the same multiplier as u=2k−1 and greater erasure cost, so only the odd gap lines need be kept. The envelope is then
```
max(y, r−(r−1)y, max_(1≤k≤floor(r/2)) [k+(1−f(k)/r)y]).
```
Consecutive lines k and k+1 meet at a strictly decreasing sequence of abscissas, r/(4k+1). Equivalently, at y=r/(4j+1) the quadratic-in-k expression peaks at the two tied adjacent integers j,j+1; differences of successive line heights decrease in k. The j line has nonnegative slope and the next has negative slope. Their maximum is at least their shared value for all y, giving a global lower bound for the envelope.

For r≥15 we have j≥3 and y≥1, so the full-circle line is at most 1. The spent-cost line y is no higher than the common value, since the positive residual arc contributes more. For r=8,…,14, j=2 and the full-circle line is r(10−r)/9 there, below the common height 2+(r−6)/9. The same check works at r=4,5. At r=6 the j=2 line is flat at 2; y=1 is feasible. If f(j)<r, the meeting is the unique minimizer in the generic formula. If r=f(j) with j≥3, the minimizing interval is [r/(4j+1),r/(4j−3)]; for r=6 it is [4/5,6/5].

At r=7, the increasing j=2 line and the decreasing full-circle line meet at y=35/43 and value 91/43; the other lines are strictly smaller. At r=2,3 only the k=1 arc term is needed. Its intersection with the full line is y=r/(r+1) with value 2r/(r+1). Two runs (r=1) are a single binary question repeated D times.

Finally f(j+x)−f(j)=(4j−1)x+2x² and f(j+1)−f(j)=4j+1. Subtracting the linear interpolation from j+x gives the exact error above. It is at most 1/[2(4j+1)].

## Exact values on infinite progressions

With uniform opening counts, take D divisible by 4j+1 and use D/(4j+1) copies of each diametric cut at the generic minimizer (r≥8 or r=4,5). The balanced-opening upper bound then has **no rounding**: if u types remain unknown, exactly u times that common count is already paid in erasures, and the surviving arc has at most u gaps. This matches the universal envelope lower bound, so the exact two-batch total is D C_r on that progression. For r=7 take 43|D and open with 5D/43 per diametric cut; for r=2,3 take (r+1)|D and open with D/(r+1) per cut; for r=6 take 6|D with D/6 per cut. For r=1 the equality holds for every D. These progressions are sufficient, not necessarily maximal.

The formula is for marked report erasures in a finite alternating circle. No mixed-fault or prime-gap implication is made.
