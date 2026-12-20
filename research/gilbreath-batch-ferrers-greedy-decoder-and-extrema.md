# The weighted Ferrers loss decodes the whole batch order

[Euler's Ferrers formula](https://github.com/eliottcassidy2000/math/blob/d4c1dec7f4103ae015b81bff0b8d0a92791e8b1e/research/euler-gilbreath-batch-reorder-ferrers-loss.md) assigns a weighted area to every reorder of two batch sizes. The scalar loss is not just a statistic: **it uniquely determines the named batch order**, with a greedy inverse. Moreover the fixed-area minimum and maximum have closed forms, so the extremum recursions are unnecessary.

Let λ_1≤⋯≤λ_r be the number of lows before each successive high; 0≤λ_j≤ℓ. Write F_Y(a)=1+Y+⋯+Y^(a−1), with F_Y(0)=0. Euler's loss divided by two is
```
S(λ)=Σ_(j=1)^r X^(j−1) F_Y(λ_j).
```
The following proof works for all integer X,Y≥2 (in particular X=2(a+1), Y=2a).

## Largest differing row dominates

Let J be the largest index where two diagrams differ, and suppose λ_J>μ_J=b. That row adds at least X^(J−1)Y^b above the competing value. All earlier rows in μ have lengths ≤b, so even discarding every positive contribution from the earlier rows in λ, the possible opposing subtotal is at most
```
F_Y(b) Σ_(j<J) X^(j−1) < X^(J−1) Y^b .
```
This follows from two geometric sums and (X−1)(Y−1)≥1. Thus loss orders the diagrams exactly by lexicographic order of (λ_r,…,λ_1).

The inverse is explicit. Given S, at stage J choose the largest k in the permitted range with X^(J−1)F_Y(k)≤S, subtract this amount, and proceed to J−1 using k as the new upper bound. The earlier residual is strictly less than X^(J−1)Y^k, which is the next candidate's increment; hence the greedy choice is exactly the true λ_J. Finishing with residual zero also tests representability. The smallest positive gap between losses is two whenever r,ℓ≥1: all losses are even, and holding every later row at length one while toggling the first row from zero to one realizes the gap.

## Closed extrema at fixed inversion area K

The diagram of **least** loss spreads K as evenly as possible across rows, with one extra in the latest rows: write K=rq+t, 0≤t<r. The lengths are q repeated r−t times followed by q+1 repeated t times. Indeed this minimizes the largest row, then the next largest, and so on; equivalently, moving a unit from a longer later row to an earlier row at least two shorter strictly decreases the weight. Its loss is
```
2 F_Y(q) F_X(r) + 2 Y^q X^(r−t) F_X(t).
```

The diagram of **greatest** loss packs complete rows at the latest end before using an earlier row: write K=ℓu+v, 0≤v<ℓ. There are u full final rows, the immediately preceding row has length v if v>0, and earlier rows are zero. This lexicographically maximizes the reversed length list. Its loss is
```
2 F_Y(ℓ) X^(r−u) F_X(u) + [2 F_Y(v) X^(r−u−1) if v>0].
```
The endpoint K=rℓ omits the bracket. Both extremizers are unique by strict lexicographic dominance. Thus ordinary inversion area has large fibers, but its geometric weighting completely separates all shapes; the marked information was in the weighting, not in the area alone.

This is an ordinary synthetic one-spike scheduling result. It gives no information about realization by consecutive primes.
