# All optimizers at the two balanced high-noise endpoints

Let A,B have the same even size s. Keep a simple graph of pair reads; every cut containing an odd number of vertices from each shore must have size at least 4s−4−t. Write H for the omitted graph. The [regular interior classification](https://github.com/eliottcassidy2000/math/blob/880d6bc922e28d2d7f723ad95d82487a63385762/research/gilbreath-pair-xor-balanced-high-noise-all-optimal-banks.md) stops at t<s−2; the [first extra-omission result](https://github.com/eliottcassidy2000/math/blob/27317b98f27e3fba41959c8e58432e44c7166c49/research/gilbreath-pair-xor-balanced-first-extra-omission.md) gave one optimizer at t=s−1. Here are **all** optimal omission graphs at both endpoints.

* At **t=s−2**: either H is regular in total degree on each shore (the two degrees sum to t), or it has the exceptional block form below with α+β=s and α,β≥2.
* At **t=s−1**: every optimizer has the exceptional block form with α+β=s+1 and α,β≥1.

In the exceptional form, pick β high vertices on A and α on B, and put all β·α edges between them. They have no other incident omissions. On the leftover vertices take **any simple graph**, allowing cross edges, with degree α−2 on A and β−2 on B. A condition on an empty leftover shore is vacuous. At t=s−2, a clique minus a perfect matching on each leftover shore is one construction when both leftover sizes are even; the classification simply requires the displayed leftover degree prescription. No connectivity or hidden restriction on the leftover graph is needed.

## Necessity

The mixed two-site cuts give d_H(a)+d_H(b)−2H_ab≤t. With α,β the two maximum degrees, α+β≤t+2. If α+β≤t, the total degree is at most st, with equality exactly for the regular option. If α+β=t+1, every maximum on one shore is adjacent to every maximum on the other. There are at most β and α maximum vertices respectively; summing the degrees gives at most s(t−1)+t+1. This is strictly below st at t=s−2 and below st+2 at t=s−1.

If α+β=t+2, every vertex of degree ≥α−1 on A must be adjacent to a fixed degree-β vertex of B, and analogously across the shores. The degree sums are therefore bounded by s(α−2)+2β and s(β−2)+2α. At both endpoints an optimal graph must attain both bounds. This requires exactly β high vertices of degree α on A, exactly α high vertices of degree β on B, and all others at the lower degrees. The high sets are completely joined and exhaust their degrees. This proves the structural necessity, using the known optimum omission counts st/2 and st/2+1.

## Sufficiency for every leftover graph

Mixed two-site cuts follow from the degree prescription. For any other relevant cut take its smaller side of size q, an even number with 4≤q≤s. Its loss is at most the total of omitted degrees on that side. Relabel the shores so α≥β.

If β≥3 this total is at most (q−1)α+β ≤ (q−1)t. If β=2 it is at most (q−1)t+2. If β=1 (only possible at t=s−1), then α=s and only one A vertex is high. For a mixed side containing one B vertex, at least q−2 of its A vertices are low, so the bound (q−1)α+β decreases by at least 2(q−2). If the cut contains three or more B vertices, that same bound decreases by at least 2(α−β). In either case the loss is at most (q−1)t+2. For q≤s−2 the two additional units are harmless at both endpoints, since
```
q(2s−q) − (q−1)t − (4s−4−t) = (q−2)(2s−q−2−t) ≥ 2.
```

For q=s, t=s−1, the cut loses at most all st/2+1 omissions, and s²−st/2−1 ≥3s−3 for s≥4. For q=s, t=s−2, the β≥3 bound works as stated. If β=2 and s≥6, either there are at least three B vertices (losing at least 2(α−β) from the degree bound), or there is just one and at least one A vertex is low (losing at least two). This reduces the loss bound back to (q−1)t. At s=4 use the total st/2=4 instead. At s=2 there are only mixed two-site cuts. Regular graphs at t=s−2 satisfy the original degree bound directly.

In particular at t=s−1, an attaining nonempty family always exists: take α=s/2+1 and β=s/2 and make the leftover shores cliques. At t=s−2 arbitrary cross edges really can occur among leftover vertices: for α=β=s/2 and s≥6, use an (s/2−2)-regular bipartite graph on the leftovers. These are exact fixed pair-read classifications, not arithmetic claims about prime windows.
