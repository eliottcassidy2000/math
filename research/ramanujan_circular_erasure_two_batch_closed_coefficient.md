# Closed form for the two-batch circular erasure coefficient

Let 2r alternating runs be queried by two batches of circular intervals with s marked erasures and no lies, and D=s+1. Solve the [sharp real-valued arc envelope](https://github.com/eliottcassidy2000/math/commit/50a0641481c78b8d6bc8a5542560f6647b9862a3), without numerically optimizing the opening. The coefficient c(r) of D is given below. The normalized number of opening reads is y=t/D.

For r=4,5 and all r≥8, put j=floor((1+√(1+8r))/4). Then
```
y = r/(4j+1),     c(r) = (r+2j(j+1))/(4j+1).
```
The small exceptions are
```
r      1       2       3       6       7
y      1      2/3     3/4      1      35/43
c      1      4/3     3/2      2      91/43 .
```
Thus fourteen runs have a special all-erased active constraint: their coefficient is 91/43, not the value 19/9 obtained by balancing the intermediate arcs alone.

## Minimizing the envelope

In normalized opening variable y, include the lines y, r+(1−r)y, and the arc lines ceil(u/2)+(1−u ceil(u/2)/r)y, 1≤u<r. For each j=ceil(u/2), the least u=2j−1 dominates the other line of the pair. Write the result as
```
L_j(y) = j + [1−j(2j−1)/r] y.
```
The successive difference is 1−(4j+1)y/r, so at y=r/(4j+1) the lines j and j+1 tie and all other arc lines lie below them. The chosen j is the last nonnegative slope; the next slope is nonpositive. This minimizes their maximum. In the displayed general cases the lines y and r+(1−r)y are no higher: y≤r, and the all-erased line is ≤y when y≥1. This covers r≥9 (for j≥3, j(2j−1)≥4j+1); r=4,5,8 are direct. At r=6 the horizontal L₂ gives 2 at y=1. At r=7 the all-erased line still dominates at the unconstrained minimum, and crosses increasing L₂ at 35/43, where all other lines are below. For r≤3 the table follows from y and the all-erased line together with the sole arc line where present.

Writing M=4j+1 gives the more precise large-r correction
```
c(r) = 1/4 + sqrt(8r−3)/4 + (M−sqrt(8r−3))²/(8M).
```
The last term is nonnegative and O(r^(-1/2)), since M is within a bounded distance of sqrt(8r−3). Thus the constant beyond sqrt(r/2) is **1/4**.

## Exact budgets on explicit progressions

Whenever t=Dy is a multiple of r, the balanced diametric first batch has exactly t/r copies of each cut. The arc lower bound and the balanced upper bound then have **no rounding discrepancy**. Thus c(r)D is the actual exact two-batch optimum, not just an asymptotic, for D divisible by 4j+1 in the general line above. The small-table progressions may use divisors 1,3,4,6,43 respectively. In particular D divisible by 43 gives the exact fourteen-run cost 91D/43. Outside such progressions the full integer arc budget remains the [exact tool](https://github.com/eliottcassidy2000/each-problem/commit/84394a1b27a550246d697ae40ff3196765262bd6).

The formula concerns returned-bit erasures on a circular guard; it does not extend to wrong replies or to a prime-wide statement.
