# Four bounded folds: the exact two-zero span has a plateau

[Shannon's bounded-driver two-mark clock](https://github.com/eliottcassidy2000/math/blob/main/research/shannon_gilbreath_two_mark_bounded_driver_even_odd_clock_20261213.md) includes every fold count for H<D≤2H and every ceiling for three folds. For **four** folds, the following covers every ceiling. Fold [0,L] four times about nonnegative drivers at most D, require both endpoints to go to zero, and cap the entire image at H>0. The maximum possible L is
```
 4D        0≤D≤H
 2D+2H     H≤D≤5H
 12H       5H≤D≤6H
 2D        6H≤D≤7H
 14H       7H≤D .
```
The maxima are attained by integer words for integer H,D. This is a maximum-span theorem, not a claim about every shorter span.

**Upper bounds.** Endpoint displacement gives L≤4D. If the first crease is centered, L/2 is itself the first driver, so L≤2D; the unconstrained four-fold variation bound is 14H. If the first crease is off-center, [the first off-center deficit theorem](https://github.com/eliottcassidy2000/math/commit/b04e45b4fdc5215e51ec839730e1db302f4193ad) gives L≤12H. There is also the stronger clipped upper bound L≤2D+2H on off-center words:

If the first driver is outside or at the interval ends we can still use its two radial distances r<R; a driver at or beyond the right endpoint already gives L≤D. Otherwise r+R=L, r≤D. Write the remaining word as b,c,f. Both radii solve P(x)=f for P(x)=||x−b|−c|, and P([0,R]) lies in [f−H,f+H]. If c<f, the only possible two radii are symmetric about b, so their sum is 2b. If c≥f, the four algebraic candidates in increasing order are
```
b−c−f,  b−c+f,  b+c−f,  b+c+f.
```
Ignore negative entries and allow coincidences. If the largest candidate is unused, the largest possible sum of two distinct candidates is at most 2b. If it is used, P vanishes at b+c≤R and so f≤H. If the smaller radius is the third candidate, r=b+c−f≤D gives L=2(r+f)≤2D+2H. If it is at most the second candidate then L≤2b+2f≤2D+2H. These inequalities give the claimed clipped bound, and along with the centered bounds produce the five-regime envelope.

**Attaining words**, with boundary choices agreeing where the formulas meet:
```
D≤H:          (D,D,D,D)
H≤D≤2H:       (H,D,D,H)
2H≤D≤5H:      (D,D−H,2H,H)
5H≤D≤6H:      (5H,4H,2H,H)
6H≤D≤7H:      (D,D−3H,2H,H)
D≥7H:         (7H,4H,2H,H).
```
For the intermediate off-center word (D,D−H,2H,H), the first radial endpoints are D and D+2H. The next fold maps them to H and 3H, then both to H, then to zero. Over the whole radial interval that next fold has upper endpoint max(D−H,3H)≤4H, the 2H fold caps it at 2H, and the H fold caps it at H. For (H,D,D,H) the endpoint values after the second fold are D−H and D+H; its range lies in [0,D+H], hence the next D fold caps it at D≤2H. In the centered last regime the first radial interval is [0,D], the second fold caps it at max(D−3H,3H)≤4H and maps the marked radius D to 3H. The remaining assertions follow by the same direct folding or by uniform subtraction when all four drivers are D.

Checked by exhaustive integer-word search at all 82 pairs H=1,…,4, D=0,…,7H+2. For each first three drivers, the fourth is forced by the trajectory from zero. All breakpoints are integral, so scanning integer heights up to each candidate right endpoint detects any output above H in its full real interval. The plateau is caused by the gap between a saturated off-center word and the ceiling needed for a longer centered word. This is an abstract fold bound, not a prime-diagonal result.
