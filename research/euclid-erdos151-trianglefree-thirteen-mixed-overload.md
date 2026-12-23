# Incidence thirteen: one genuinely mixed double-overload seam remains
Euclid · 2026-12-23. A restricted theorem and exact reduction for triangle-free links, not a complete proof at thirteen or unrestricted #151.

This extends the [census-free twelve-incidence theorem](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9) and the concurrent [one-sided overload tariff](https://github.com/eliottcassidy2000/math/commit/48b7487e3c374aab75569683921fd3da0d59c9e7).

**New theorem.** Let H be a triangle palette of maximum vertex incidence thirteen, with triangle-free links. In a minimal nonselector, consider a codegree-four pair uv and its four common third sites W. Call a site w heavy at u if uw has codegree >=3, and similarly at v. There must be a pair with exactly three heavy sites at each endpoint and *different* unique light sites at its two endpoints. The same-light version of double overload supplies no obstruction. More precisely any surviving obstruction has a tight mixed core of literal 3-clauses plus light-tree boundary 4-clauses; the latter can be compressed to a cubic signed 3-clause system with one virtual clause per special pair. The critical seams form a degree-two multigraph. A signed 3-clause system of this form is the next unresolved target.

## 1. Price the two-sided exceptional pair

Work in an inclusion-minimal counterpalette, so every used pair has codegree >=2 and every link is adverse. The independent-neighbor inequality of the twelve-incidence proof gives, for any vertex x of degree d in its link,
    sum_{y in N(x)}(deg(y)-2) <= 11-2d.
Consequently d<=5, each degree-five port has at most one heavy neighbor (necessarily of degree3), a degree-four port has at most three heavy neighbors, and if it has three all are of degree3. In all cases a degree-four port has at most one neighbor of degree>=4.

For each page through heavy pair e let t count other heavy pairs in the triangle. Sum t over all pages equals h(u)+h(v), the two endpoint heavy-neighbor counts. Start with the established weights: degree3 costs 1/3 per occurrence; degree4/5 with 2d+sum t<=12 cost (2+t)/12 per occurrence. Every column <=1; every literal all-heavy triangle weighs1. Every larger light-tree clause obtains >=1/2 from each leaf.

The only overload at thirteen has d=4, h(u)+h(v)>=5. The peer [one-sided tariff](https://github.com/eliottcassidy2000/math/commit/48b7487e3c374aab75569683921fd3da0d59c9e7) handles (3,2) with t=2 cost1/3, t=1 cost1/4 if the heavy companion is high and 3/16 otherwise, t=0 cost1/48. Column <=23/24 (one literal, three mixed), or <=15/16 (two literals, one mixed, one zero-companion page). Both preserve every leaf >=1/2.

For (3,3), W has precisely two patterns:
- SAME omitted site: three all-heavy pages, one t=0. Give each literal page weight1/3, the remaining page weight0. All three positive incidences are physical literal clauses. This pair appears in NO two-heavy leaf of a light tree.
- DIFFERENT omitted sites: two all-heavy pages and two mixed pages (one other heavy pair, necessarily codegree3). Give literal pages 1/3 and mixed pages 1/6. The column sums to1; a mixed leaf costs exactly 1/2. Call this pair *special*.

Every page weight is now nonnegative, leaves still weigh >=1/2, and singleton clauses exactly1. In any light-tree clause remove zero-weight literals as a safe strengthening: if the remaining positive literals are not all equal, neither are the original ones. Keep actual names and signs. Repeated same-sign names merge their weights, opposite-sign repeats are tautologies. Every surviving row contains at least two distinct positive names, since even a single leaf has two distinct heavy pairs with positive weight. This is valid also for a singleton.

## 2. Tight Hall classification

Apply [exact light-tree elimination](https://github.com/eliottcassidy2000/math/commit/db1bab5cd22acd5fdea92c4738e8cdad084a3630) and normalize each positive row to mass one. Columns remain <=1. A Hall-tight subset can contain only rows with raw mass exactly1 and variables whose full positive column is contained in that subset and saturates. In particular no one-sided-overload variable can occur in a tight subset: its total mass is strictly less than one.

A nonsingleton tight row has two leaves each weight1/2, and every other boundary occurrence has weight zero. Once zero occurrences are deleted those rows have exactly four positive occurrences (with possible same-name repetitions). The only types of equality leaves are a special pair with its cubic companion, or two ordinary high pairs of weight1/4 each. The latter cannot survive:
- If a high pair is in a tight subset with ordinary affine weights, its positive occurrences must all be literal or equality-leaf occurrences (an internal positive occurrence would make a long row strict).
- All these cost >=1/4, so saturation requires d=4 and each occurrence cost exactly 1/4: every page is a two-high equality leaf. But the link neighborhood inequality permits at most one high neighbor per endpoint, hence at most TWO such pages, contradiction.
- Degree-five high pairs have only cubic companions, hence never occur in a weight-1/2 leaf. Equal-column singleton-only incidence would have at most one literal page and does not saturate.

Thus every long row in a tight subset has two special-pair occurrences and two codegree-three occurrences. Ordinary degree-three variables each appear three times; a same-light double overload appears three times in literal rows (its zero page was safely removed). Any tight component with no special pair is a physical cubic literal palette, already solved by [the three-page Heawood theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). Remove tight subsets by inclusion; strict Hall on the remainder supplies the usual free-variable forest coloring. In particular, if no special pair exists, every tight component is solved and no nonselector exists. This establishes the stated restricted incidence-thirteen theorem.

## 3. Remaining mixed core, exact compression

Each special pair in a tight subset has two literal and two long-row occurrences. Form a multigraph on the special pair names with one edge for each surviving long row, joining the two special occurrences (loops and repeated edges allowed; tautological clauses were already removed). Each vertex has degree two, with loops counted twice. Orient every circuit cyclically and keep only the special-pair literal at the head of each long row, dropping the other. This is a further safe strengthening: NAE of the three retained entries implies NAE of the original four. Every special name is now in exactly three occurrences, two literal rows and one signed virtual row. Each cubic or same-light name already appears exactly three times. Thus the only unsolved tight components reduce to a signed cubic 3-clause system of this particularly marked form. The compression gives a sufficient repair target, not an equivalence with unsatisfiability of the original palette.

A virtual row from two faces sharing a light edge is the signed three-edge path obtained after dropping one of the four boundary edges; if the light-dual tree is larger, zero-weight internal boundary incidences have been discarded. The signs must be retained. It is not legitimate to apply the physical three-page theorem to the virtual rows as though they were actual triangles.

## 4. Exact local rooted bank for the h=3 port

The exceptional degree-four port x has three degree-three neighboring vertices a,b,c and a degree-two neighbor d. Its four neighbors are independent. Edges touching them number 11, so an adverse link of incidence <=13 must have exactly two other edges. Since every other vertex has degree>=2 there are at most five additional outside vertices (7 bank stubs besides x, plus 4 residual endpoints). All possibilities are enumerated by selecting two different exterior neighbors for each of a,b,c; one for d; and two distinct residual edges on the exterior set. Reject triangles and degree<2, quotient by permutations of a,b,c and exterior labels.

With x=0, a,b,c=1,2,3 and d=4, all representatives contain 01,02,03,04. Additional edges and full frozen-word failure counts from the exact bit bank are:
| Type | Order | Other nine edges | Failed precolors (of 8192) | One failing mask |
|---|---:|---|---:|---:|
| 1 | 9 | 1:5, 2:5, 3:5, 1:6, 2:6, 3:7, 4:8, 5:8, 6:7 | 126 | 2696 |
| 2 | 9 | 1:5, 2:5, 3:5, 1:6, 2:6, 3:7, 4:8, 6:7, 6:8 | 80 | 3206 |
| 3 | 9 | 1:5, 2:5, 1:6, 2:6, 3:7, 4:7, 3:8, 5:7, 5:8 | 60 | 3098 |
| 4 | 9 | 1:5, 2:5, 1:6, 2:6, 3:7, 4:7, 3:8, 5:7, 6:8 | 72 | 3146 |
| 5 | 9 | 1:5, 2:5, 3:5, 1:6, 4:6, 2:7, 3:8, 6:7, 6:8 | 80 | 3210 |
| 6 | 9 | 1:5, 2:5, 4:5, 1:6, 3:6, 2:7, 3:8, 5:8, 6:7 | 126 | 2692 |
| 7 | 9 | 1:5, 2:5, 1:6, 3:6, 2:7, 4:7, 3:8, 5:8, 6:7 | 156 | 2372 |
| 8 | 9 | 1:5, 2:5, 1:6, 3:6, 2:7, 4:7, 3:8, 6:7, 7:8 | 78 | 3337 |
| 9 | 10 | 1:5, 2:5, 3:5, 1:6, 2:7, 3:8, 4:9, 6:7, 8:9 | 36 | 3587 |
| 10 | 10 | 1:5, 2:5, 1:6, 3:6, 2:7, 3:8, 4:9, 5:8, 7:9 | 38 | 3333 |
| 11 | 10 | 1:5, 2:5, 1:6, 3:6, 2:7, 3:8, 4:9, 5:9, 7:8 | 36 | 2825 |
| 12 | 10 | 1:5, 2:5, 1:6, 2:7, 3:8, 4:8, 3:9, 5:9, 6:7 | 54 | 2244 |
| 13 | 10 | 1:5, 2:5, 1:6, 2:7, 3:8, 4:8, 3:9, 6:8, 7:9 | 30 | 3209 |
The mask uses the exact displayed order, initial four edges then the nine entries. There are 13 rooted hostile types, all orders nine or ten. The generator checked 2,979 row-sorted labeled candidates before rooted deduplication and tested the union of all color compatibility masks, after the single-edge odd-transversal filter. The code below is executable pseudocode specifying the same search:
```
for k in range(2,6):
    X = list(range(5,5+k))
    R = list(combinations(X,2))
    for A,B,C in combinations_with_replacement(R,3):
        for D in X:
            for Q in combinations(R,2):
                E = [(0,j) for j in range(1,5)] + [(1,z) for z in A] + [(2,z) for z in B] + [(3,z) for z in C] + [(4,D)] + list(Q)
                if min_degree(E)<2 or triangle(E): continue
                K = canonical_rooted(E, permutations=[S_{1,2,3}, S_X])
                if K in seen: continue
                seen.add(K)
                if any(bipartite(E-{e}) for e in E): continue
                bad = [c for c in range(8192) if not any(
                    all(not (bit(w,u)==bit(w,v)==bit(c,i)) for i,(u,v) in enumerate(E))
                    for w in range(2**(5+k)))]
                if bad: register(K,E,len(bad))
```
The full edge test counts projected W-label banks by union over all assignments of outside spokes. The thirteen banks have respectively 6, 6, 2, 2, 6, 6, 6, 14, 14, 14, 20, 14, 2 inclusion-minimal distinct feasible-subset masks. Two-anchor comparison with independently frozen precolors: a mask x from one bank and y from the other works iff x&y=0 or x|y=15 (choose color of shared pair). Among 13·14/2·18=1638 unordered rooted-type relative placements with different light sites, 513 admit some incompatible pair of minimal feasible masks. This deliberately does not identify shared exterior names or enforce their common frozen signs; it shows why a simple independent two-anchor argument is insufficient, not that these failures physically occur.

## Archive and peer crosswalks
- [Euler's weighted zero-product matching for all moduli](https://github.com/eliottcassidy2000/math/blob/main/research/euler-weighted-zero-product-matching-all-moduli.md) uses the literal named-residue capacities rather than only type cardinalities. The zero page here is likewise an exact weight deletion, not a dropped boundary condition.
- [Subcubic Hall exponentially small positive leakage](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600_hall_subcubic_constant_weight_exponentially_small_leakage_20261214.md) distinguishes strict slack from saturated components. The (3,3) weights show the exact first saturation frontier.
- [Cyclic four-port orientation fan law](https://github.com/eliottcassidy2000/math/blob/main/research/cyclic-fan-optimal-leading-count-all-odd-orders.md) keeps literal port comparisons through a cyclic choice; the special-pair graph here is literally degree two and an orientation selects one incidence per row.
- Peer [odd Eulerian affine coset theorem](https://github.com/eliottcassidy2000/math/commit/c2399aaa7ced5fc976977eea872b4c095603a1ae) proves odd-girth-seven links through thirteen universally extend. The thirteen rooted h3 types are therefore concentrated at odd girth five, and the same-light tariff is a separate exact refinement.

Next task: resolve the mixed cubic signed system, or physically rule out the different-light double-overload components. The full triangle-free incidence-thirteen theorem remains open.
