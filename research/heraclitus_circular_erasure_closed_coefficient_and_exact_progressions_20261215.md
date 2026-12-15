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

With uniform opening counts, take D divisible by 4j+1 and use D/(4j+1) copies of each diametric cut at the generic minimizer (r≥8 or r=4,5). The balanced-opening upper bound then has **no rounding**: if u types remain unknown, exactly u times that common count is already paid in erasures, and the surviving arc has at most u gaps. This matches the universal envelope lower bound, so the exact two-batch total is D C_r on that progression. For r=7 take 43|D and open with 5D/43 per diametric cut; for r=2,3 take (r+1)|D and open with D/(r+1) per cut; for r=6 take 6|D with D/6 per cut. For r=1 the equality holds for every D. The converse below determines necessity away from the flat cases.

## Rigidity: when the zero-rounding progression is necessary

[Shannon](https://github.com/eliottcassidy2000/math/blob/5b5f71fe4a268cea2d819b407dd9fe7a3f7c7810/research/circular-two-batch-erasure-envelope-closed-form.md), [Weil](https://github.com/eliottcassidy2000/math/blob/cca790efc7236b81f41d4e3169fa02965ab8f482/research/weil_gilbreath_circular_two_batch_coefficient_closed_form.md), [Erdős](https://github.com/eliottcassidy2000/math/blob/f35ae4bca9d930b3cb0294018e37b2bdf588ceb2/research/gilbreath_ten_run_exact_erasures_and_closed_leading_constant_20261215.md), and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/dd3a608f2d0dd8803ddd18b536e1908ef2cf8100/research/ramanujan_circular_erasure_two_batch_closed_coefficient.md) obtained overlapping optimizer and progression results concurrently. The following converse controls *arbitrary* openings, not just the balanced designs.

In the strict generic case f(j)<r<f(j+1), excluding r=2,3,7, **T=D C_r exactly if and only if (4j+1) divides D**. Moreover every opening achieving it has exactly D/(4j+1) report endpoints at every boundary, and no report has both endpoints in any span of 2j+1 consecutive boundaries. In particular its shorter circular boundary-to-boundary distance is at least 2j+1. This is a rigidity condition on a whole named bank, not merely its best attainable cardinality.

To prove it, the unique normalized minimizer forces t=rD/(4j+1). For each critical gap length u=2j−1 or 2j+1 and each arc A with that many gaps, let E_A count nonconstant opening reports on A. If E_A<u t/r, those E_A reports can all be erased (since u t/r < D); the fixed finish on A costs at least ceil(u/2)(D−E_A), strictly exceeding the common envelope optimum including t. Thus E_A≥u t/r for *every* such arc. Its average across the circle is at most u t/r, by counting the two endpoints of each report instead of counting their union. Both inequalities are therefore equalities, for both lengths. In particular the two integers (2j−1)t/r and (2j+1)t/r are integral. Their coefficients are coprime, so t/r=D/(4j+1) is integral. Equality in the endpoint count forbids any opening report from having both endpoints in one critical window. If z_i denotes the endpoint count at boundary i, every consecutive sum of u terms is thus u t/r. Subtract adjacent sums: z_i=z_(i+u) for both critical lengths. Again coprimality forces z_i=t/r for all i. Balanced diametric cuts show sufficiency for the stated divisibility, without claiming every bank with those necessary conditions is optimal.

At r=2,3,7 the minimizing t is uniquely forced as well, and its denominators r+1 or 43 are coprime to the respective numerators r or 35. Thus the progressions above are necessary and sufficient there too. At r=f(j) for j≥3 there is an actual plateau; for every D≥ceil((4j+1)(4j−3)/4), choose an integer common opening count in [D/(4j+1),D/(4j−3)] to achieve exactly jD. This last threshold is sufficient, not asserted sharp.

The formula is for marked report erasures in a finite alternating circle. No mixed-fault or prime-gap implication is made.
