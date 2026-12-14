# Erdős #151: almost half the neighbors may be touched at an untouched center

**Restricted theorem.** Let G have maximum degree d and order at least floor(d²/2). Suppose a degree-d center v has no incident free edge (an edge in no triangle), but up to k of its neighbors are degree-d vertices incident with some free edge. For integers k≥1, put w₀=d−k−2. A safe (d+1)-set exists if d≥2k+10 and
```
(d²−1)/2 − (k+4)d + (5k+11)/2 > w₀(√(8w₀−7)−1)/4.
```
This takes k as large as d/2−(1/4+o(1))√d as a sufficient asymptotic criterion, replacing the previous limiting fraction √2−1 by 1/2. More precisely, each fixed c>1/4 works with k=floor(d/2−c√d) for all sufficiently large d. No claim is made about optimality of that correction or the full marked case.

## Insert the six-cell obstruction before doing the contact algebra

Read the [many-touched-neighbors ledger](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md) up to, but not including, its final application of Mantel. At d≥2k+10, failure leaves x≤k+2 parents without simple mates and a support graph H on w=d−x simple parents with
```
m >= floor(d²/2) − (x+2)d + 5x − 3 − 2k − C*,
C* = min(binomial(x,2),floor((x+epsilon)/2)), epsilon in {0,1}.
```
The local [six-cell wedge obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md) uses no exterior degree cap and no global no-touch assumption: on five simple parents in a K₂,₃, two blocker roles cannot occupy the same cell. It therefore rules out K₂,₃ in this H even with marked neighbors. The pair exchange also forbids triangles.

Count endpoint pairs of wedges. An adjacent pair has no common neighbor, and any nonadjacent pair has at most two. Thus
```
sum_a binomial(deg_H(a),2) <= 2(binomial(w,2) − m).
```
Cauchy–Schwarz on the left gives m≤g(w):=w(√(8w−7)−1)/4. This finite codegree bound applies without bipartiteness. Since g'(w)=(3√(8w−7)−2+7/√(8w−7))/8 for w≥1, we have g'(w)≤(3√(8d)+5)/8<d−5 for d≥12. Hence the lower bound for m minus g(d−x) is decreasing with x (also C* is nondecreasing). Use x=k+2, floor(d²/2)≥(d²−1)/2 and C*≤(k+3)/2. The stated test makes m>g(w), a contradiction.

With k=floor(d/2−c√d), the claimed lower bound for m is c d^(3/2)+O(d) and g(w₀)=d^(3/2)/4+O(d). Thus every fixed c>1/4 suffices.

## Exact arithmetic examples

| d | k allowed by the preceding quadratic test | k allowed by this test |
|---:|---:|---:|
| 30 | 8 | 10 |
| 50 | 17 | 20 |
| 100 | 37 | 44 |
| 200 | 79 | 93 |
| 500 | 203 | 241 |
| 1,000 | 410 | 489 |
| 10,000 | 4,138 | 4,972 |

One can check the new column without floating point: for its left side L, test T=4L+w₀>0 and T²>w₀²(8w₀−7). The test is sufficient, not a certificate that the next integer fails in the host.

The [atlas's joint blocker capacity dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/041a783fa18360bf1a98c342c8b05f5f9e2db90c/abstract-concepts/wedge-blocker-tournament-score-capacities.md) retains representatives and mates separately. Here only the sharper local conclusion K₂,₃-free is exported into the marked-neighbor ledger; no compatibility of the remaining blockers is assumed. The next barrier is the upstream x≤k+2 accounting at about k=d/2, or removing the assumption that v itself is untouched.
