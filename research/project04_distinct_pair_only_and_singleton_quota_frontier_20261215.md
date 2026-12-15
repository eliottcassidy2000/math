# Exact distinct-pair distance and the price of a singleton quota

Use the Project 04 native peak-two model: g named factors, each native rank d, and one read per distinct unordered pair or distinct singleton. A signed depth difference x∈{−1,0,1}^g is detected by pair ij exactly when x_i+x_j≠0, and by singleton i exactly when x_i≠0. Distance h means at least h detections for every nonzero x, as in the [complete distinct frontier](https://github.com/eliottcassidy2000/math/blob/51bf4363a4471880eaa473d51776ae4b41f860ee/research/project04-native-distinct-reports-complete-frontier.md). An inventory with R reads of which S are singletons costs (2R−S)d. The theorem concerns untagged genuine native integer histogram counts and whole returned faults.

## Pair-only frontier, all orders and distances

Forbid all singleton reads. The exact minimum number of distinct pairs is:

- **h=1:** impossible for g<3; otherwise g.
- **h=2:** impossible for g<4; six at g=4; otherwise g+1.
- **h=3:** impossible for g<5; at g=5,6,7,8 the minima are 9,10,11,13; for g≥9 it is ceil(3g/2).
- **h≥4:** impossible for g≤h; otherwise ceil(hg/2).

Each possible minimum has rank exactly twice its address count times d. In particular at odd g and odd h≥5 with h<g the singleton can be eliminated for **one extra native copy and zero extra addresses**.

### Odd-order construction

Let g,h be odd with 5≤h<g; write k=(h−1)/2, m=(g−1)/2. On Z/g take the cycle power with offsets ±1,…,±k and add the m disjoint edges (i,i+m) for i=1,…,m. These are new since m>k; they miss just 0. This is the same architecture as [the independent odd-order singleton construction](https://github.com/eliottcassidy2000/math/commit/7c3f7f367d22089684a4559c18cc2b20f4814515). **Add the unused pair (0,m)** instead of its singleton. The resulting degree sequence is h at all vertices except m, where it is h+1.

Every cut of the base cycle power with at least two vertices on each shore has at least 2k+1 edges (lemma below). Thus every proper support with both shores nonsingleton pays h detections in the base. The final bank has degree at least h and handles both kinds of singleton shores. Full support requires a separate check, because the new pair need not see the sign at zero: if g≥2h−1, the g consecutive triangles force at least ceil(g/2)≥h same-sign edges already in the base. If g≤2h−3, the base plus matching, before the new pair, has (gh−1)/2 edges, so every signing has at least
```
(gh−1)/2 − floor(g²/4) = [g(2h−g)−1]/4 ≥ (3h−5)/2 ≥ h.
```
Here g is odd, h<g, and the quadratic decreases on g>h. The two cases exhaust odd g. The incidence bound R≥ceil(hg/2) certifies optimality. If hg is even, use the [original simple pair circulant](https://github.com/eliottcassidy2000/math/blob/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81/research/project04-native-distinct-circulant-pair-bank.md). For h≥g, one name alone has at most g−1 possible detecting pairs.

**Cut lemma, with no external graph-theorem assumptions.** For the connected cycle power C_g^k, k≥2 and g≥2k+3, its edge connectivity is 2k by the connected vertex-transitive cut argument. For completeness, if a global minimum shore of smallest size has an intersecting different translate, their union is proper (both shores have size ≤g/2). Submodularity yields a smaller minimum shore. Hence translates are equal or disjoint, the shore is a coset of a subgroup, and its external degree is constant. A shore of size s≤2k has at least s(2k−s+1)≥2k exits; a larger shore has at least one external neighbor at each vertex and hence more than 2k exits. This proves the connectivity claim.

If a nonsingleton minimum shore exists with both sides of size ≥2, take a smallest such shore A of size ≤g/2. A two-vertex shore has at least 4k−2>2k exits, so |A|≥3. If A overlaps a different translate in ≥2 vertices, submodularity makes the intersection a smaller nonsingleton minimum shore; if they overlap in exactly one vertex, posimodularity makes the two differences smaller nonsingleton minimum shores. In both cases the complements also have size ≥2. Thus the translates are equal or disjoint and A is a coset of a proper subgroup. Both nearest cyclic neighbors leave each vertex, since the subgroup does not contain 1. For |A|≥2k this gives ≥4k exits; for 2≤|A|<2k the bound s(2k−s+1)>2k applies. Contradiction.

### Low distances without singletons

For h=1, each connected component needs an odd cycle, since a bipartite component cancels with alternating signs. A triangle with attached leaves gives g edges and suffices for any g≥3. For h=2, the incidence lower bound g cannot be attained because it forces a disjoint union of cycles, each admitting a signing with at most one monochromatic edge. For g=5 use two triangles meeting in one vertex, and for g≥6 join disjoint triangles by a path through all remaining vertices. A proper shore with one exit must contain a triangle: its only cut edge is a bridge, and each bridge separates the triangles. A full signing sees both triangles. At g=4 even K₄ needs all six edges: delete a pair and place that pair on one side of a balanced signing, leaving at most one monochromatic edge. K₄ itself passes. At smaller g K_g fails.

For h=3, K_g fails when g≤4. Eight edges on five vertices force two disjoint missing pairs by minimum degree three. A balanced signing making both missing pairs monochromatic leaves at most two detections. Nine edges suffice (K₅ minus one edge). The g=6,8 lower bounds already hold with singleton and repeated reports by [the exact distance-three table](https://github.com/eliottcassidy2000/math/blob/32232493c706269b896bcf870bc6fd7d8d7ed504/research/project04-distance-three-native-peak-two-all-orders.md). The pair-only witnesses below give the missing upper bounds for g=6,7,8. The degree-three triangle replacement in that table preserves simplicity, adds two names and three pairs, and can be iterated at a new cubic vertex, so the g=7 witness gives every odd g≥7. The [existing cubic expansion](https://github.com/eliottcassidy2000/math/blob/9e1f56dfab08ab1be730d05b321436271227f61d/research/project04-odd-native-newton-path-parity-augmentation.md) gives the pair-only lower-bound inventory for every even g≥10.

```js
const cases=[
 [5,"01 02 03 12 13 14 23 24 34"],
 [6,"01 02 04 12 13 14 15 25 34 35"],
 [7,"01 03 06 12 15 24 25 34 36 45 46"],
 [8,"01 04 07 12 15 16 24 25 35 36 37 47 56"]
];
for(const [g,str] of cases){
 const E=str.split(" ").map(s=>[+s[0],+s[1]]);let best=Infinity;
 for(let mask=1;mask<3**g;mask++){
  let x=[],n=mask;for(let i=0;i<g;i++,n=Math.floor(n/3))x.push([0,1,-1][n%3]);
  best=Math.min(best,E.filter(([i,j])=>x[i]+x[j]!==0).length);
 }
 if(best!==3)throw Error([g,best]);
}
```

## Exact singleton quotas for g>h≥4

Let Q=binom(g,2). If exactly S singleton names are prescribed (0≤S≤g), then every inventory size in the closed interval
```
          ceil((hg+S)/2) ≤ R ≤ Q+S
```
is feasible and nothing outside it is. The rank is (2R−S)d. The result holds for any specified S names, by vertex relabeling. This is not the same as requiring a fixed cyclic order on those names.

The lower bound is 2R−S≥hg; the upper bound is the available alphabet. To attain the first point, when S≡hg mod 2, start from the incidence-tight bank with zero or one singleton according to that parity. Split pairwise disjoint pairs with neither endpoint a singleton into the two corresponding singleton reads. A split never loses a detecting read. The matching of enough such pairs is supplied by [the all-address frontier](https://github.com/eliottcassidy2000/math/blob/dbb37b60f17aee8384fcac3a90469ef8643844bf/research/project04-distinct-newton-budget-above-saturation.md): consecutive pairs in the even-product cases, or the near-antipodal matching in the odd-order singleton bank just described. Use exactly the number of splits needed. If S≥1 has the opposite parity, build S−1 at rank hg, then add one of the remaining singleton reads to reach rank hg+1. The only missed parity case is S=0 with hg odd, which the new pair-only bank supplies at rank hg+1. Finally add unused pairs to cover the stated interval at fixed S.

Consequently if only **at most B singleton slots** may be used (0≤B≤g), the complete feasible interval is ceil(hg/2)≤R≤Q+B, and the minimum rank at exactly R is
```
                     d · max(hg,2R−B).
```
Indeed choose S=min(B,2R−hg). It is ≤g and ≥0 by construction. If S=B the alphabet bound follows from R≤Q+B; otherwise R−S=hg−R≤floor(hg/2)≤Q. This includes the zero-singleton parity gap and specializes to the already known unrestricted B=g formula.

The cut proof borrows the archive's distinction between [signed cancellation and a cut with named shores](https://github.com/eliottcassidy2000/math/commit/e2c9c1f84f5df468e24ae5496a48f6169824b3bb); the quota proof uses the [exact-versus-noisy-trace register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) to keep the read alphabet separate from ranks. These are finite observer statements, not arithmetic coefficient robustness or global descent.
