# Erdős #151: nearly half the neighbors of an untouched maximum-degree center may be touched

**Restricted theorem.** Let d≥64, let n≥floor(d²/2), and let v be a degree-d vertex of a graph with maximum degree d. Suppose v meets no free edge and at most d/2−sqrt(d)/4−6 of its neighbors are degree-d vertices meeting free edges. Then there is a safe (d+1)-set. There is no total free-edge cap. This improves the fixed-fraction boundary sqrt(2)−1 in [Gauss's many-mark theorem](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md) to any fixed fraction below one half for sufficiently large d. The center itself remains untouched.

## Insert the six-support obstruction before using density

Use the [degree-variable contact ledger](https://github.com/eliottcassidy2000/math/blob/53c1922999419333bc80eb8f670ec6b833000e51/research/erdos151_no_touch_all_degrees_from_nine_20261214.md), with p allowed full-degree marked parents, x=d−w parents without a simple mate, y=D−w, ε=d mod 2, and f=floor(d²/2). Always −p≤y≤2. The crossing free-edge supply is at most (d−3)D+(d−2)p. With A≤D+p, the ordinary-outsider bound and the clean bound C≤(x+ε)/2+(e−e₀) give
```
(d−3)x−(d−4)y ≤ (d−1)p+6+2ε.
```
This algebra does not require D<d: when D≥d the supply bound is simply loose. Hence
```
x ≤ X = min(d, p+2+floor((2p+4+2ε)/(d−3))).
```

The number m of distinct double-free supports among the w=d−x simple parents is bounded below by
```
m ≥ f−2d−3 + x+y − floor((x+ε)/2) − (d−3)min(x,y+p) − p.
```
Indeed the contacts at nonsimple parents cost at most (d−3)min(x,y+p)+p, of which A−w are already spent on nonsimple usable mates. Subtract that residual from the double-free outsider count u−k₀−A−t. Then apply the ordinary-outsider bound to k₀; its slack absorbs the e−e₀ term in C. The support graph is triangle-free by the mate-to-mate free edges, and K_(2,3)-free by [the exclusive marks lemma](https://github.com/eliottcassidy2000/math/blob/a6a61e61ebff60381fecf95a7b7e45f2dd28b7a7/research/erdos151_degree_nine_no_touch_uncapped_20261214.md). That local lemma uses only simple mates and double-free representatives, not a no-touch assumption at the host level.

For w>0 each nonadjacent pair has at most two common neighbors and each adjacent pair none. Therefore Jensen gives
```
2m²/w−m ≤ sum_v binom(deg(v),2) ≤ w(w−1)−2m.
```
In particular m≤w^(3/2)/sqrt(2). The exact one-variable bound above is stronger in small degrees: minimize over y at y=min(2,x−p), then compare with both Mantel and this codegree inequality for each integer 0≤x≤X.

## An explicit large-degree uniform cutoff

Put P=d/2−sqrt(d)/4−6. For d≥64 and p≤P, the bound on X gives x≤p+3≤P+3. Dropping favorable terms in the lower bound gives
```
m ≥ f−2d−4−2P−(d−3)x.
```
The derivative in x of this last bound minus (d−x)^(3/2)/sqrt(2) is at most −(d−3)+3sqrt(d)/(2sqrt(2))<0. It thus suffices to compare at x=P+3. There the lower bound is f−dP+P−5d+5, at least d^(3/2)/4+d (P≥0). Meanwhile d−P−3=d/2+sqrt(d)/4+3≤d, so the mean value theorem gives
```
(d−P−3)^(3/2)/sqrt(2)
 ≤ d^(3/2)/4 + (9/8)sqrt(d)(sqrt(d)/4+3)
 ≤ d^(3/2)/4 + 45d/64.
```
This contradicts the upper bound. The improvement comes from the common-neighbor restriction, not a stronger claim about the number of simple mates.
