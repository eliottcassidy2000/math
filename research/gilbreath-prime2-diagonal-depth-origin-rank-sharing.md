# Diagonal address motion also shares high rank in the Gilbreath collar

The [consecutive-block bound](https://github.com/eliottcassidy2000/math/blob/d345b0362687dccc059993fa57fb6782469b85ab/research/gilbreath-prime2-consecutive-depth-blocks-share-high-rows.md) shares high rows when the origin stays fixed. A one-block increase of origin can also share a row direction, even though the formal labels differ. Combined with the [three-view budget](https://github.com/eliottcassidy2000/math/blob/260b29d740e0812f388db8867b8f2aa3df2aef15/research/gilbreath-prime2-three-selector-xor-sharp-endpoint-budget.md), this gives a test that measures actual address jumps, not just fixed-origin runs.

On the same physical ribbon put Q=16384, K=2048. From each surviving free turn of age m take its ordinary corner atom with E=m−1−QK≥0 and origin c (the fixed physical origin minus L_m+1). Record the distinct visited cells (s,d)=(floor(c/Q),floor(E/Q)), in chronological order. Both coordinates are nondecreasing so each cell occurs in one group. Let N be the number of cells, and let J be the number of successive pairs of cells whose increment is **not** one of (0,1), (1,0), (1,1). Then a candidate failure under the same prime anchor and gap cap must satisfy
```
N + 1 + J ≥ 3933.
```
In particular, a route whose visited cells are connected by unit steps must occupy **at least 3,932 cells**, even if its origin keeps moving. A configuration with N=2,500 needs at least 1,432 jumps larger than the allowed steps. The static test does not show whether the real primes allow those jumps.

## The common high direction at a diagonal step

Write f_(s,d)(t)=binom(s,d−t) mod 2, with negative lower index interpreted as zero. On each of the even pure, mixed, and odd pure banks, the ordinary corners at cell (s,d) contribute high vectors only from
```
V(s,d)=span{f_(s,d), f_(s,d−1)}.
```
For even and mixed this is Lucas on the two halves of the same physical mask; odd pure is their sum before cropping rows. The shared low filter merely combines three adjacent physical column reads within a half and does not increase the span. The exact Pascal relation is
```
f_(s+1,d) = f_(s,d) + f_(s,d−1).
```
When moving to (s,d+1), the new pair explicitly contains the old top row. When moving to (s+1,d), its top row lies in the old span. When moving diagonally to (s+1,d+1), the new *bottom* row lies in the old span. Each of the three unit steps therefore adds at most one dimension to the span already accumulated. This argument does not even require the common vector to be nonzero: a zero generator likewise adds no dimension. A larger jump adds at most two. Cropping any bank to its actual row range cannot raise its rank.

Starting with two dimensions for the first cell, the three-bank sum is at most 3·(N+1+J). Their required free rank sum is at least 11,797 under the cited hypotheses. That budget is unchanged if one uses the ordinary corner atoms instead of the exactly equal rational packets: the same projection, low filter and two deleted columns are applied to the same free contribution. Taking the ceiling of 11,797/3 proves the inequality.

One may also retain the earlier fixed-origin run count as a separate veto. The new condition is useful precisely when a route appears to escape it by moving from one origin band to the next without a genuine gap in the paired address. It is a necessary pattern, not a proof of Gilbreath's conjecture.
