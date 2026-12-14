# Erdős #151: one touched parent is allowed at degree at least twelve

**Restricted theorem.** Let G have maximum degree d≥12 and order at least floor(d²/2). Suppose a degree-d vertex v is incident with no free edge, and at most one vertex in S=N(v) of degree d is incident with a free edge. Then G has a (d+1)-set containing no ambient maximal clique of size at least two. No assumptions are imposed on free edges outside N[v]. This neither covers all marked centers nor solves #151.

Start with [Lagrange's degree-variable contact ledger](https://github.com/eliottcassidy2000/math/blob/53c1922999419333bc80eb8f670ec6b833000e51/research/erdos151_no_touch_all_degrees_from_nine_20261214.md). Use its notation u,e,D,w,A,t,k,C and u₀,e₀,δ,ε. Since v is untouched, the link has no isolate. The ordinary-outsider and usable-mate arguments are unchanged. Marked parents of free crossing edges are deficient except possibly for the one touched full-degree parent. Thus A≤D+1 and w≤D+1. Deficient parents have at most d−3 free crossing contacts; the possible full-degree parent has at most d−2. No bound on individual outsider degrees is used.

Set x=d−w and y=D−w. As before,
```
−1 ≤ y ≤ 2,     y+t+2δ ≤ 2,
k ≤ 2−y−t−2δ+C,
C ≤ min(binomial(x,2), floor((x+ε)/2)+(e−e₀)).
```
When x≥4, D<d. The free contact inequality is now
```
2(u−k)−A−t ≤ (d−3)D+(d−2),
(d−2)(x−y) ≤ d−1+2+ε−2(u−u₀)+t+2k
             ≤ d+5+2ε−2y+x .
```
For the last bound substitute k, drop −t and the net nonpositive slacks, and bound 2C≤x+ε+2(e−e₀). Therefore (d−3)x−(d−4)y≤d+5+2ε. At x≥4,y≤2 the left side is at least 2d−4, impossible for d≥12. Hence x≤3.

Among the x nonsimple parents, at most min(x,y+1) can carry a free crossing edge not already accounted for as an upper capacity: w of the at most D+1 potentially marked parents are already simple. The total free-crossing capacity there is at most (d−3)min(x,y+1)+1. Subtract the A−w slots already used by nonsimple usable mates. Of the u−k−A−t double-free outsiders, at least the following number then lie on pairs of simple parents:
```
m ≥ u−k−w−t−(d−3)min(x,y+1)−1
  ≥ u₀−d+x−3+y−min(binomial(x,2),floor((x+ε)/2))
      −(d−3)min(x,y+1).
```
The slack 2δ pays for dropping e−e₀ from the bound on C. The simple supports are distinct (duplicate representatives and a simple mate allow a safe swap), and the support graph is triangle-free because each of its edges forces a free edge between the two mates.

Minimize over integer −1≤y≤2. With f=floor(d²/2), the bounds for x=0,1,2,3 are respectively
```
f−2d−5,  f−3d,  f−4d+4,  f−5d+9−ε.
```
Each strictly exceeds (d−x)²/4 for d≥12. For the last row check d=12 directly (21>81/4); for d≥13 use f≥(d²−1)/2 and ε≤1, after which the quadratic difference is positive at 13 and increasing. The other rows already have positive differences from d=12 with this same lower bound on f. This contradicts Mantel.

Setting the single touched-parent allowance to zero recovers the analytic d≥10 proof unchanged under the *local* no-touch condition: its proof never uses absence of touched degree-d vertices outside N[v]. Together with [the localized degree-nine ledger](https://github.com/eliottcassidy2000/math/blob/9ae9ecf5f504dc300f9d94b7297cbfe3a49198de/research/erdos151_degree_nine_local_no_touch_center_20261214.md), the local no-touch result therefore holds for every d≥9. The one-touch improvement above starts at d=12.
