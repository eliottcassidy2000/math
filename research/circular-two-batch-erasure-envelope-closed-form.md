# Closed form for the two-batch circular erasure coefficient

Start with the [exact integer arc formula](https://github.com/eliottcassidy2000/each-problem/blob/84394a1b27a550246d697ae40ff3196765262bd6/research/euclid-circular-two-batch-pure-erasures-all-orders-20261215.md). There are 2r alternating circular runs, D-1 marked erasures, no lies, and repeated interval reports in two batches. Write T_r(D) for the optimum. The arc formula gives a closed leading coefficient, including one exceptional circle size, and an exact ten-run integer budget.

## Closed leading coefficient

Let h be the least positive integer with h(2h-1)>=r. Then
```
C_2=4/3, C_3=3/2, C_7=91/43,
C_r=(r+2h(h-1))/(4h-3) otherwise.
```
In the three exceptional cases, a minimizing normalized opening is respectively 2/3, 3/4, 35/43. In all other cases choose y=r/(4h-3), where y=t/D. In particular the fourteen-run exception comes from the all-erased branch, not a different parity of the arc cost.

To see this, after removing floors, the maximum over nonempty arcs only needs odd gap counts 2j-1: the next even count has the same finish multiplier j and a cheaper residual requirement. The objective is the maximum of the line y, the all-erased line r-(r-1)y, and
```
A_j(y)=j+(1-j(2j-1)/r)y,    1<=j<=floor(r/2).
```
At fixed y>0 the argmax over j is the integer nearest r/(4y)+1/4, clipped to the available range. The slopes of A_j decrease with j. The first crossing from a nonpositive active slope to a nonnegative one is therefore between h and h-1, at y=r/(4h-3), if h is available. When the h slope is zero this gives a valid endpoint of the minimizing interval. The all-erased line is inactive at that choice for r=4,5,6,8 by substitution and for every r>=9 because y>=1. For r>=9, this follows directly for h=3 and, for h>=4, from r>=(h-1)(2h-3)+1>=4h-3. For r=7 the all-erased line is still above the arc minimum; its decreasing branch meets the increasing A_2 at y=35/43. At r=2,3 there is just A_1, whose intersection with the all-erased line gives the other two exceptions. The line y cannot beat the arc maximum at any of the displayed minimizing openings, since A_1(y)-y=1-y/r>0 there.

For finite D, round the minimizing opening upward. This adds less than one opening report relative to the continuous opening; every continuous finish term can only decrease. Restoring the floor inside the residual adds less than j for an arc with coefficient j, and only arcs with gap count less than r/y can have a positive discrete finish. Thus T_r(D)=C_r D+O(sqrt(r)), uniformly in D and r, improving the O(r^2) estimate from independent rounding of multiplicities. More explicitly,
```
0 <= T_r(D)-C_r D < 1+ceil(r/(2y)).
```
This is an additive bound, not an assertion that rounding C_r D always works.

Keeping the continuous maximum over j instead of the nearest integer gives r/(8y)+1/4+y/(8r) for the arc part of the finish, with an error at most y/(2r) while the optimum is interior. Since the minimizing openings above have y of order sqrt(r), minimizing the continuous expression after adding y gives
```
C_r = sqrt(r/2)+1/4+O(r^(-1/2)).
```
The constant 1/4 comes from using odd, not averaged, arc sizes.

## Ten runs: exact integer formula

For r=5 the answer is ceil(9D/5) except D=1 and D=3, when it costs one more. A matching opening for D=5m+j, j=0,1,2,3,4, is respectively
```
5m, 5m, 5m+2, 5m+2, 5m+4.
```
Check the all-erased term and the one-gap and three-gap terms. The latter two dominate all the other arc terms. For j=1 the all-erased term only spoils this choice at m=0; the same holds for j=3. At D=1 and D=3, direct substitution of t with t<=ceil(9D/5) rules out that lower value; larger t cannot achieve it. The integer lower bound in all other cases follows from the leading coefficient 9/5, which bounds the exact optimization from below even at finite D.

The closed form agrees with the [independent arc-envelope analysis](https://github.com/eliottcassidy2000/math/blob/50a0641481c78b8d6bc8a5542560f6647b9862a3/research/gilbreath-all-circular-orders-two-batch-erasure-asymptotic.md). It only prices returned-bit erasures, not lies, label faults, or the prime wall.
