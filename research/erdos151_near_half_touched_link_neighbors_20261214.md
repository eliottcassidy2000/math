# Erdős #151: nearly half the link may be touched

**Restricted theorem.** Let G have maximum degree d and order at least floor(d²/2). Suppose some degree-d center v has no incident free edge, but up to k of its neighbors may be degree-d vertices incident with free edges. For k≥1, the following condition guarantees a safe (d+1)-set:
```
d ≥ 2k+10,
w = d−k−2,   f=floor(d²/2),   ε=d mod 2,
f−(k+4)d+3k+7−floor((k+2+ε)/2) > w(sqrt(8w−7)−1)/4.
```
In particular **d≥ceil(2k+sqrt(k)+12)** suffices. This allows k=d/2−O(sqrt(d)), improving the earlier fixed proportion below sqrt(2)−1. It still requires the center itself to be untouched. For example, at d=40 this criterion allows 15 touched link parents rather than 13 under the [earlier quadratic comparison](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md).

## A smaller ceiling pays for the marks

In the earlier proof, all contact accounting up to the density comparison is unchanged. It gives x≤k+2 nonsimple parents, and at least
```
m ≥ f−(x+2)d+5x−3−2k−C*(x),
C*(x)=min(binomial(x,2),floor((x+ε)/2))
```
simple supports, distinct in a graph on s=d−x vertices. That graph must be triangle-free **and** K_(2,3)-free: a triangle would give a triangle of forced free edges among mates, and the bipartite rectangle is ruled out by the [six-support wedge contradiction](https://github.com/eliottcassidy2000/math/blob/a6a61e61ebff60381fecf95a7b7e45f2dd28b7a7/research/erdos151_degree_nine_no_touch_uncapped_20261214.md). This is the same common-neighbor mechanism as the degree-eleven improvement in [Euler's ledger](https://github.com/eliottcassidy2000/each-problem/blob/8c701225d5857afc57f2775ddfbe8d1363480367/erdos-151/one-touched-neighbor-degree-eleven.md), applied now to the full parameter range.

Every adjacent pair has zero common neighbors, and every nonadjacent pair at most two. Therefore
```
2m²/s−m ≤ Σ_v binomial(deg(v),2) ≤ 2[binomial(s,2)−m].
```
Solving gives m≤T(s)=s(sqrt(8s−7)−1)/4. This bound is deterministic and uses no regularity hypothesis. It is enough to compare the lower bound with T(d−x) at x=k+2: as x increases by one the lower bound decreases by at least d−5, whereas T(d−x) decreases by at most (1+1/sqrt(2))sqrt(d)<d−5 for d≥12. Indeed T'(s)=(sqrt(8s−7)−1)/4+s/sqrt(8s−7) is at most (1+1/sqrt(2))sqrt(s) by s≤8s−7≤8s. This proves the criterion.

## Convenient integer bound

For this part use the weaker ceiling s sqrt(s/2), whose derivative is 3sqrt(s)/(2sqrt(2)). With x=k+2 the lower bound is at least
```
d²/2−(k+4)d+(5/2)k+5.
```
Let z=sqrt(k)≥1 and d₀=2k+z+12. At d₀ the lower bound is z³+7z²+8z+29. Here s=z²+z+10 and sqrt(s/2)≤z+2, so the ceiling is at most z³+3z²+12z+20. Their difference is at least 4z²−4z+9>0. For d≥d₀ the gap increases: the lower derivative is d−k−4=s−2 and the ceiling derivative is 3sqrt(s)/(2sqrt(2))<s−2 for s≥12. Taking the ceiling of d₀ proves the stated integer threshold.

The archive draws were [Paley five-cycle pair incidence](https://github.com/eliottcassidy2000/math/blob/b771cb742b197f05b2eac3746709773a59bde634/01-canon/theorems/THM-309-five-cycle-design-paley.md) for counting the same two-point projection from both sides, [Macaulay flag versus resultant factors](https://github.com/eliottcassidy2000/math/blob/6d8295afff4f76cdb9c636c52aac1a5750d98a78/01-canon/theorems/THM-2942-macaulay-extraneous-flag-factor-and-pluecker-mutation.md) for keeping the structural obstruction separate from the initial density bound, and [named endpoint transport through Chan–Pak returns](https://github.com/eliottcassidy2000/math/blob/9f5bdfaea3a2debeaac8d076c0367d5006aca71a/05-knowledge/results/zero_ready_strong_switch_20261103/INCOMING.md) for retaining actual labels when a count alone would hide compatibility.
