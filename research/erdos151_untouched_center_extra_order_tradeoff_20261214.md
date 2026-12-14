# Erdős #151: an untouched center with arbitrarily many touched neighbors

**Theorem.** Let G have maximum degree d≥25 and at least
```
floor(d²/2) + ceil(d/4 + sqrt(d)/8 + 2)
```
vertices. If there is even one degree-d vertex with no incident free edge (an edge in no triangle), then G has a set of d+1 vertices containing no ambient maximal clique of size at least two. Every neighbor of that vertex may be touched, and free edges elsewhere are unrestricted. This is a sufficient order bound, not an extremal threshold and not a solution of [Erdős #151](https://www.erdosproblems.com/151).

The [degree-nine pruning proofs](https://github.com/eliottcassidy2000/math/blob/d8a72d74e6db05dc5a054517c6e06c43c3fa2891/research/erdos151_untouched_degree_nine_center_order_46_20261214.md) convert extra order to a budget for actual vertex deletions. Here no vertex is deleted: order slack directly lowers the number of possible nonsimple parents. Each extra vertex reduces the effective mark parameter by two, with a one-edge cost in the final simple-support density bound.

## Retain the order slack when paying for marks

Use [the many-mark contact inequalities](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md). The center is untouched, so its link has no isolated vertex. In their notation let k bound the number of touched full-degree parents; x=d−w is the number of parents without simple mates; y=D−w, where D is the total degree deficit of the link. Let u,e be the exterior size and link edge count, with baselines u₀=floor(d²/2)−d−1, e₀=ceil(d/2), and slacks δ_u=u−u₀, δ_e=e−e₀. Write z₀ for the ordinary outsider count, t for the high-contact exceptional count, and ε=d mod 2. Suppose δ_u≥ℓ, and set j=k−2ℓ. We use j≥0 and d≥2j+10.

If no safe set exists, their incidence bounds, without dropping δ_u or δ_e, give
```
y+t+2δ_u+2δ_e ≤ 2,
z₀ ≤ 2−y−t−2δ_u−2δ_e+C,
2C ≤ x+ε+2δ_e .
```
Here C bounds ordinary outsiders with exactly two link contacts. For crossing free edges the lower bound is 2(u−z₀)−A−t, with A≤D+k usable mates; the upper bound is (d−3)D+k(d−2). Substituting and retaining the order terms yields
```
(d−3)x−(d−4)y ≤ k(d−1)+6+2ε−6δ_u−2δ_e−t .
```
Since y≤2−2ℓ, this implies (d−3)x≤j(d−1)+2d−2+2ε. If x≥j+3, the reverse inequality would require d≤2j+7+2ε, contrary to d≥2j+10. Hence x≤j+2.

Now keep the same order slack in the lower bound on m, the number of distinct double-free supports on the simple parents. At most min(x,y+k) nonsimple parents can touch a crossing free edge, and their total crossing capacity is at most (d−3)min(x,y+k)+k. Subtract the A−w slots belonging to nonsimple usable mates. Using the bound on z₀ and C≤C*(x)+δ_e, where C*(x)=min(binomial(x,2),floor((x+ε)/2)), gives
```
m ≥ f−2d+x−3+y−C*(x)−(d−3)min(x,y+k)−k+3ℓ,
f = floor(d²/2).
```
The minimum of the y-dependent part over all y≥−k is at y=x−k. Substitution gives
```
m ≥ f−(x+2)d+5x−3−2j−C*(x)−ℓ.
```
This establishes the effective parameter j and the one-edge penalty per extra order unit.

## The codegree test pays the residual penalty

The graph on the w=d−x simple parents is triangle-free and K₂,₃-free, by the forced mate edges and the [six-cell wedge obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md). The [near-half codegree proof](https://github.com/eliottcassidy2000/math/blob/00b659b5be9415da64bad11c416f3200e02d1fe9/research/erdos151_marked_neighbors_near_half_by_codegree_20261214.md) gives m≤U(w)=w(sqrt(8w−7)−1)/4. As there, the difference between the lower and upper bounds decreases with x. At the worst x=j+2, a sufficient finite test is therefore
```
floor(d²/2) − (j+4)d + 3j+7 − C*(j+2) − ℓ > U(d−j−2),
j=k−2ℓ ≥0,   d≥2j+10 .
```

For the headline bound take k=d and ℓ=ceil(d/4+sqrt(d)/8+2). For d≥25 these choices give 0≤j≤d/2−sqrt(d)/4−4 and d≥2j+10. The generous explicit gap in the near-half proof, before the new cost ℓ, is at least
```
19d/16 − 67 sqrt(d)/32 − 5 − 2/sqrt(d).
```
Since ℓ≤d/4+sqrt(d)/8+3, after paying it the gap is at least
```
15d/16 − 71 sqrt(d)/32 − 8 − 2/sqrt(d),
```
which is positive for d≥25 (put z=sqrt(d)≥5 and use monotonicity). The forbidden support chart follows. This argument uses no assumption on free edges other than the existence of the one untouched maximum-degree center.

## Scope after the all-contact improvement

[The all-contact argument](https://github.com/eliottcassidy2000/math/blob/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055/research/hadamard_erdos151_unmarked_center_quadratic_plus4_20261214.md) replaces the headline unrestricted-neighbor order allowance by four extra vertices. The distinct use of the present estimate is below that allowance: at d=100 it certifies 44, 46, 48, or 50 touched neighbors at order 5000, 5001, 5002, or 5003, respectively. In each case j=44 and the simple-support density lower bound before the order penalty is 316, while U(54)<268. This interpolation still uses only double-free support incidences.
