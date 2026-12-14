# Erdős #151: the uncapped no-touch theorem for every degree at least nine

**Theorem.** Let G have maximum degree d≥9 and at least floor(d²/2) vertices. If no edge in no triangle meets a degree-d vertex, then G has a set of d+1 vertices containing no ambient maximal clique of size at least two. No upper bound on the total number of such edges is needed. The result for d=9 is the [uncapped contact ledger](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md). For **all d≥10** the following argument is analytic, without a profile enumeration. The marked condition and the full [Erdős #151](https://www.erdosproblems.com/151) inequality are separate.

## Incidence bookkeeping at degree d

Write S=N(v) at a degree-d vertex v. A *free* edge lies in no triangle. Assume there is no safe (d+1)-set. Let u=|V−N[v]|, e=|E(G[S])|, D=Σ_(a∈S)(d−deg(a)), and let L=d(d−1)−2e−D be the number of S-to-exterior contacts. Put u₀=floor(d²/2)−d−1, e₀=ceil(d/2), and δ=(u−u₀)+(e−e₀)≥0. The link has no isolated vertices because each edge from v is nonfree, so e≥e₀. As before call an outsider ordinary if it has no free S-contact. Let k count ordinary outsiders, t count nonordinary outsiders with at least three S-contacts, w count simple mates (outsiders with just one S-contact, which is free), and A count usable mates (one free S-contact and at most two S-contacts in total).

The following are the degree-variable versions of the [contact inequalities used at degree nine](https://github.com/eliottcassidy2000/math/blob/048303f08e35f476c750deaa2ce518b6ace97285/research/erdos151_no_touch_sixty_five_total_free_edges_forced_outside_charges_20261214.md). For clarity their counts are rederived here.

* Two usable mates cannot have the same parent a: they miss each other because their a-contacts are free, so they can replace a in S. Their remaining contacts are single and nonfree. Each usable parent has degree at most d−1 by no-touch. Thus w≤A≤D.
* Every ordinary outsider with at most two S-contacts can be added to S safely unless it has exactly two contacts forming a link edge. A link edge supports at most one such ordinary site: if there are two, replace one endpoint by both sites; any triangle on the remaining endpoint and both sites is extended by the removed endpoint. No link edge incident to a simple parent can carry such a site, since that site's parent can be replaced by it and the simple mate. The number of these ordinary sites is therefore at most C=min(e−ceil(w/2),binom(d−w,2)).
* Counting contacts yields L≥2u−w+t+k−C. Nonordinary outsiders have at least two contacts other than the w simple mates, and each of the t contributes at least one more. Their free contacts number at least 2(u−k)−A−t: a nonordinary outsider not usable and not in t has exactly two contacts, both free. On the parent side every free contact attaches at a deficient site with room for at most d−3 exterior contacts, since it already sees v and at least one link neighbor. Thus 2(u−k)−A−t≤(d−3)min(d,D).

Set x=d−w, y=D−w, and ε=d mod 2. Since d(d−1)−2e₀=2u₀+2, the ordinary-contact inequality is
```
k ≤ 2 − y − t − 2δ + C .
```
Also y+t+2δ≤2 follows from L≥2u−w+t alone (all ordinary sites have at least two contacts). In particular y≤2.

## At most two parents lack a simple mate

If x≥3 then D=d−x+y<d. Insert A≤w+y and 2u₀=d²−2d−2−ε into the crossing-free contact inequality. Rearranging gives
```
(d−2)(x−y) ≤ 2+ε−2(u−u₀)+t+2k
           ≤ 6+2ε−2y+x .
```
The last step uses the displayed bound on k, nonnegative slacks, and C≤e−ceil(w/2)≤(x+ε)/2+(e−e₀); the term 2(e−e₀) is absorbed by −4δ. At d≥10, this requires 7x−6y≤8. But x≥3 and y≤2 give 7x−6y≥9. Hence x≤2.

## The simple support graph is now too dense

There are u−k−A−t double-free representatives, whose only contacts to S are two free edges. Among the nonsimple parents, at most min(x,y) are deficient and have room for these contacts. Their exterior free capacity, less the A−w non-simple usable mate contacts already spent there, bounds the number of representatives with a nonsimple parent. Thus the graph on the w simple parents has at least
```
m ≥ u−k−w−t − (d−3)min(x,y)
  ≥ u₀−d+x−2+y−C − (d−3)min(x,y)
```
distinct edges. Distinctness holds because two representatives on the same pair together with a simple mate could safely replace that pair. The graph is triangle-free: each support forces the two simple mates adjacent by a free edge, since those mates and the representative could otherwise replace the pair.

Taking the least value over y=0,1,2 and using C≤binom(x,2) gives:

| x | Simple-parent support lower bound |
|---|---:|
| 0 | floor(d²/2)−2d−3 |
| 1 | floor(d²/2)−3d+2 |
| 2 | floor(d²/2)−4d+6 |

For x=0 and x=1 the bounds exceed (d−x)²/4 for d≥10. For x=2 this is true for d≥11. These are just quadratic inequalities; replacing floor(d²/2) by (d²−1)/2 still gives the strict inequalities at the first stated degrees and an increasing margin thereafter. Mantel excludes every one of these cases. In the remaining case d=10,x=2, the lower bound is 16 on eight simple parents. Mantel forces K₄,₄, but its K₂,₃ subchart is forbidden by the [wedge-shore obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md). This completes the extension.

The degree bound and order scale are both used in forcing almost every link site to carry a simple mate. The result is not a claim that the marked-center case disappears or that the safe-set size reaches H(n) for arbitrary n and d.
