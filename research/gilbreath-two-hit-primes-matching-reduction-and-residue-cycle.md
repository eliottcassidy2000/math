# Two-hit guards reduce exactly to a matching above the half-span

Work in the odd-slot coordinate on [0,H]. Let C be a finite subset of **required composite** slots still uncovered by the fixed small wheel, and let P be the slots required prime. A prime q∈(H/2,H] can be used as a guard by choosing a residue mod q avoiding P. Include every legal singleton slot, and for every legal two-slot residue include its edge connecting the two slots. A guard prime can be assigned at most one residue. All conclusions here concern modular cover certificates, not actual primes.

If each guard prime is allowed at most one legal two-hit edge, the double-hit choices are a bipartite graph with a unique prime label per edge. But even without that uniqueness, there is an **exact matching reduction whenever singletons have unrestricted private supply**. Assume for each C-slot there is a separate singleton guard available that can legally delete just that slot, not used by any double-hit edge. Then the minimum number of extra guards needed is
```
|C| − (maximum size of a matching whose edges have distinct prime labels).
```
To prove the lower bound, take an arbitrary cover. Assign each slot to one guard that covers it. A guard assigned two slots gives an edge; those edges are disjoint and have distinct labels. The minimizing cover can conversely use a maximum such matching and finish all other slots with private singletons. If no prime labels repeat, ordinary bipartite matching suffices, and Kőnig's theorem gives a dual certificate. If labels repeat, the color constraint is essential; do not apply ordinary Kőnig without a reason to drop it. The private supply exists in the unrestricted CRT model by using distinct primes >H, because these see each slot in its own residue, but not necessarily within a fixed finite prime bank.

## A stronger obstruction for cycles

Every allowed distance q is an odd prime (apart from the exceptional small span with q=2, which is omitted in this paragraph). Each edge crosses the midpoint. An even cycle imposes the alternating relation Σ_alternate q = Σ_other q, with all primes taken with actual edge multiplicities. In particular, if a simple four-cycle has sorted left endpoints a<b and sorted right endpoints c<d, write x=c−b, s=b−a, t=d−c. The four edge lengths are
```
x, x+s, x+t, x+s+t.
```
As they are odd, s and t are even. Modulo 3, either 3 divides s or t, or one of the four labels is 3: if both s,t are nonzero mod 3, the four residues hit 0. More generally every four-cycle with labels greater than each of 2 and 3 has **one shore gap divisible by 6**. For prime 5 there is another exact independent gate: the residue of x must avoid {0,−s,−t,−s−t}. Thus a four-cycle veto can be checked on its two shore gaps before evaluating all four guards. This is a necessary filter, not a claim that the fold-40 candidate list is exhausted.

The piece that matters for proof verification is the same as the [shared-incidence principle in the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): charge each deletion to one actual guard, and retain its named prime until after maximizing the matching. The [rectangular slope fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rectangular-gap-fence-unique-negative-slope.md) is a second instance of keeping the mark on the overlap instead of treating the two sides independently.
