# A degree-preserving switch crosses the whole second distance band

The [first pair-column obstruction at small sizes](https://github.com/eliottcassidy2000/abstract-structures/blob/ff36c97ea1a12c12e96919fffec02006135acebc/abstract-concepts/nemenyi-first-pair-column-obstruction-small-orders.md) obtained 8, 9, 12 at five, six, and seven holes. The next result treats all larger sizes and every target before supports of size three must be checked.

**Theorem.** Keep every binary pair loop on n≥7 holes and add distinct triple loops. For every 2n−3≤d≤3(n−3), the exact minimum number of triples giving distance at least d is
```
M(n,d)=ceil(n(d−n+1)/3).
```
Thus the [previous first-band budget](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/nemenyi-tournament-pair-bank-optimal-odd-loop-augmentation.md) extends through this entire band without extra cost for pair columns. The constraints do not disappear: a degree-preserving switch satisfies them at the first threshold, and incidence bounds take over thereafter.

## Proof

Write r=d−n+1, m=ceil(nr/3). Singletons require minimum triple degree r, hence at least m triples. As n≥7 and d≥2n−3, m≥d: equivalently nr≥3(r+n−1), which follows from r≥n−2 and (n−3)(n−2)≥3(n−1). The count also satisfies m≤C(n,3), since r≤2n−8≤C(n−1,2).

Choose an unrestricted balanced bank of m triples by the single-vertex exchanges from the first-band proof. Its degrees are floor(3m/n) or ceil(3m/n), hence r or r+1. At the initial target d=2n−3, a pair fails its lower bound only when its incidence columns are identical. Two identical columns force degree exactly n−2=r and the complete pair-star: every triple containing the pair must be present. No third vertex can share their column, since only one triple contains any fixed three vertices.

For twin pair u,v, choose a selected triple {a,b,c} disjoint from {u,v}. By twinness, every triple containing exactly one of u,v is absent. The two replacements {u,a,b} and {v,a,c} are therefore both absent for any such triple. The removed triple {u,v,a} exists, the chosen disjoint triple exists since m>n−2, and the swap preserves degrees. It destroys the twins u,v. It cannot create other twins: the pair-star gave each outside vertex a distinct private row, and only one such row is removed. For u or v versus an outside vertex, at least n−3 pair-star triples remain and at most one contains the outside vertex. Thus exactly one twin pair is removed without introducing a new one. Repeat.

Two columns cannot be complementary, at any target in this band, if their sum of degrees is less than m. At the initial target n≥9 this holds from m−2 ceil(3m/n)≥r−2>0, using n≥9 and r=n−2. At n=7, m=12 and r=5: 3m=36 on seven vertices, so only one degree is 6; the largest pair sum is 11. At n=8, m=16 all degrees are 6, so the largest sum is 12. This deals with support pairs at d=2n−3. At larger d there is no need for a twin repair: for a pair, its triple report weight w satisfies
```
w ≥ 2r−2(n−2) ≥ d−2n+4,
m−w ≥ m−2 ceil(3m/n).
```
For n≥9 the latter is at least r−2≥d−2n+4. At n=7 the remaining target is 12, where m=14 and m−2 ceil(3m/n)=2. At n=8 the remaining targets are 14 and 15, giving m=19 and 22 and bounds 3 and 4 respectively. For singleton complements m−h_v≥r: since 3≤n/2 and m≥ceil(nr/3), the mean degree also obeys 3m/n≤m−r, hence so does its ceiling. The all-one report has weight m. Every middle support with 3≤|S|≤n−3 already has pair weight at least 3(n−3). This exhausts all differences.

## Connections checked

The [Ferrers Hall–Smith walk](https://github.com/eliottcassidy2000/math/blob/27a920028e282319d361c7b7f48e53b1f5f6c54f/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md) eliminates a generic oracle by retaining slack after the relevant lower-order checks. Here degree slack removes every genuinely new two-coordinate issue except identical incidence columns at the first pair threshold. The [dyadic Zeckendorf rail](https://github.com/eliottcassidy2000/math/blob/27a920028e282319d361c7b7f48e53b1f5f6c54f/05-knowledge/results/dyadic_zeckendorf_ternary_smoothing_20261207/README.md) motivates keeping a marked coordinate while changing chart: the repair preserves degrees exactly and changes which vertex is named by the selected triple. The [Mondrian affine collision spectrum](https://github.com/eliottcassidy2000/math/blob/27a920028e282319d361c7b7f48e53b1f5f6c54f/research/mondrian-24-affine-shape-collision-spectrum.md) likewise singles out a pairwise collision mechanism, but its affine deformation changes lengths while this switch preserves the full degree sequence.
