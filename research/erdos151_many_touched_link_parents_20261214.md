# Erdős #151: many touched neighbors of one untouched center

**Restricted theorem.** Let G have maximum degree d, at least floor(d²/2) vertices, and a degree-d vertex v with no incident free edge. Suppose at most k of its neighbors are degree-d vertices with an incident free edge. For every integer k≥1, a sufficient condition for a safe (d+1)-set is
```
d ≥ 2k+10
and
d²−(2k+12)d−k²+6k+16 > 0.
```
In particular d≥ceil(5k/2)+10 suffices. This allows an asymptotic proportion up to any fixed constant strictly below sqrt(2)−1 of the neighbors to be touched maximum-degree vertices. The center is still required to be untouched and the full problem remains open.

## Pay for local marks before testing density

Use [the degree-variable contact ledger](https://github.com/eliottcassidy2000/math/blob/53c1922999419333bc80eb8f670ec6b833000e51/research/erdos151_no_touch_all_degrees_from_nine_20261214.md) and [the one-mark refinement](https://github.com/eliottcassidy2000/math/blob/1114d8127f9c30a1fd22786950734e89317679ac/research/erdos151_one_touched_parent_high_degree_20261214.md). Keep their notation: x=d−w is the number of nonsimple parents, y=D−w, C bounds ordinary outsiders with two contacts, t counts high-contact exceptional outsiders, k₀ counts ordinary outsiders, and δ is the nonnegative contact slack. Here k is the supplied bound on touched full-degree parents, not k₀. The untouched center gives minimum link degree one. The number of usable mates A is at most D+k, hence y≥−k. The ordinary contact bounds stay
```
y+t+2δ≤2,
k₀≤2−y−t−2δ+C,
2C≤x+ε+2(e−e₀).
```
A deficient parent has at most d−3 crossing slots and one touched full-degree parent has at most d−2. Therefore 2(u−k₀)−A−t≤(d−3)D+k(d−2). If x≥k+3, use A≤D+k to obtain, just as in the one-mark calculation,
```
(d−2)(x−y)≤k(d−1)+6+2ε−2y+x.
```
Equivalently (d−3)x−(d−4)y≤k(d−1)+6+2ε. But x≥k+3,y≤2 imply the left side is at least (k+1)d−3k−1, which exceeds the right side at d≥2k+10. Thus x≤k+2.

Among x nonsimple parents, at most min(x,y+k) can touch a crossing free edge. The aggregate capacity there is at most (d−3)min(x,y+k)+k. Subtract the A−w slots of nonsimple usable mates. Counting distinct double-free supports among the simple parents and absorbing e−e₀ into the contact slack gives
```
m ≥ f−2d+x−3+y−C*−(d−3)min(x,y+k)−k,
C*=min(binomial(x,2),floor((x+ε)/2)),
f=floor(d²/2).
```
For fixed x≤k+2 the worst y in [−k,2] is x−k, so
```
m ≥ f−(x+2)d+5x−3−2k−C*.
```
Subtract (d−x)²/4. This difference is decreasing in x, since the x-dependent part is x(5−d/2)−x²/4−C*. Thus it is enough to test x=k+2. With f≥(d²−1)/2 and C*≤(k+3)/2, four times the difference is at least d²−(2k+12)d−k²+6k+16, positive by hypothesis. The simple support graph is triangle-free by the forced mate edges, a contradiction.

At d=5k/2+10 the polynomial is k²/4+6k−4>0, and then increases in d. For k/d tending to a fixed positive α, the leading coefficient after division by d² is 1−2α−α²; the first inequality also holds for α<sqrt(2)−1. This accounts for the stated asymptotic range.
