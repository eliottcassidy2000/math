# The complete mod-15 label/repeat tariff in three coordinates

The [two joint label-repeat cuts](https://github.com/eliottcassidy2000/each-problem/blob/7c8920965afc62faa2a72bda5c0996c792ddea6d/gilbreath/three-loss-mod15-joint-label-repeat-cuts.md) and [ordered repeat polygon](https://github.com/eliottcassidy2000/math/blob/3b5de84ebd96ad0902dca168ecbef39d5f85bb2e/research/gilbreath-three-loss-repeat-polygon-mod15_20261215.md) are projections or faces of a single exact three-dimensional region. Write B for the number of starting labels in prime classes ±7, R₃,R₅ for same-residue transitions, and D=2Q−N for lifted displacement at quotient sum Q. In stationary units (b,r,s)=15(B,R₃,R₅)/D when D>0, the polytope is given by b,r,s≥0 and the following eight facets a b + β r + γ s≤d. For an open slab, in original counts the corresponding inequalities are
```
   15(a B + β R₃ + γ R₅) ≤ d D + h(u₀)−h(u_N),
```
so the last column gives a valid endpoint-free additive allowance.

| (a,β,γ,d) | h in unit order 1,2,4,7,8,11,13,14 | range |
|---|---|---:|
| -2,1,0,1 | -1,-18,-7,-13,0,-6,-25,-12 | 25 |
| -1,-1,1,1 | -19,-6,-10,-1,-18,-9,-28,0 | 28 |
| 1,0,0,2 | -12,-1,-9,-6,-10,-7,0,-4 | 12 |
| 3,-1,-2,3 | -48,-24,-36,-24,-45,-33,0,-21 | 48 |
| 0,1,2,5 | -5,0,-5,-5,0,0,-5,0 | 5 |
| 0,0,1,2 | -11,0,-8,-5,-9,-6,-14,-3 | 14 |
| 1,-1,0,1 | -6,-8,-12,-18,-5,-11,0,-17 | 18 |
| 1,0,1,3 | -9,0,-12,-15,-6,-9,-6,-12 | 15 |

For example, this adds the lower bound on a linear combination of repeats
```
  15(3B−R₃−2R₅) ≤ 3D+48.
```
At the proposed cap B=23049658618 and D≤172872439636 this forces R₃+2R₅≥34574487924. In particular if R₅ is tiny, the new bound forces about three times as many mod-3 repeats as the previous B−R₃ cut alone. This test complements the [one-point mod-105 singleton veto](https://github.com/eliottcassidy2000/each-problem/blob/b1299511a113f3fdf29474da1bbb15617aa59922/gilbreath/three-loss-singleton-parity-run-count-veto.md); neither establishes the distribution on an actual consecutive-prime slab.

## Completeness and checks

Use u=P/4 mod 15 and c(u,v)=[u+8−v]_15. The ±7 mark is u∈{2,13}. To verify one row, check all 64 oriented pairs against
```
 d(2c(u,v)−1)−15(a 1_(u∈{2,13})+β 1_(u=v mod 3)+γ 1_(u=v mod 5)) ≥ h(v)−h(u).
```
Telescoping proves the finite inequality, including extra complete turns when the true gap quotient exceeds its residue minimum. Together with the nonnegative octant these halfspaces give exactly the following vertices, each listed with a witness cycle (subtracting the half-gap baseline and dividing each cycle's marks by its integer winding D/15):
```
0,0,0 : neutral bounce 1↔8
0,1,0 : 1→4
2,3,0 : 1→7→13→2→8
2,5,0 : 1→7→13→4→11→2→8
0,1,2 : 1→7→14→4→11
0,0,1 : 1→8→7→14→4→11
1,0,2 : 1→8→13→2→7→14→4→11
1,1,2 : 1→8→13→4→11
1,0,0 : 2→4→11→13
2,1,1 : 2→7→13
2,3,1 : 2→7→13→4→11
```
One can check completeness without a large convex-hull routine: intersect every independent triple of the eleven facet planes by integer Cramer's rule and retain a point only when it passes all inequalities. The listed points are exactly the resulting eleven vertices; all eight nontrivial faces are genuine. Each nonzero vertex has a witness cycle of positive winding and mean quotient strictly above 3/4. Mix these cycles with neutral bounces (six-state pair coverage not required) to fill the corresponding polytope for a fixed excess-cost budget; appending finitely many connecting transitions if one wants a single walk costs only O(1) for any fixed mixture. The origin can be included at any fixed cost budget, or in D-normalized units by using a zero-mark winding cycle. This proves the stationary compatibility region and the necessary finite witnesses, not exact open-slab attainability at prescribed endpoints.
