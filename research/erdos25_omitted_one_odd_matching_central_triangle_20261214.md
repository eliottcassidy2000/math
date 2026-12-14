# The central triangle is the odd omitted-one price

This finishes the odd-order case of [Parmenides's omitted-one fractional price](https://github.com/eliottcassidy2000/abstract-structures/blob/2a4eb46fe1008d78551da781494a78a39c7d0030/abstract-concepts/erdos25-omitted-one-pair-bill-fractional-matching.md). It concerns the finite guard certificate, not the original density conjecture.

Let n=2m+1 and sorted weights w₁≤⋯≤wₙ be positive. The minimum fractional perfect matching cost with complete edge prices wᵢwⱼ is obtained by joining opposite ranks i,n+1−i for i=1,…,m−1 and placing weight 1/2 on each edge of the central triangle on m,m+1,m+2. Under Parmenides's near-equal condition (n−1)(max c−min c)≤min c, the exact fractional pair-guard bill on all (n−1)-sets is thus
```
(2/(n−2)) [Σ_(i=1)^(m−1) w_i w_(n+1−i)
             +(w_m w_(m+1)+w_m w_(m+2)+w_(m+1)w_(m+2))/2].
```
The matching statement has no near-equal condition; that condition is used only by the transfer from matching cost to guard price.

**Proof.** First suppose the weights are distinct. If two positive edges of a matching are disjoint, they must be nested in weight order: of all pairings of four distinct sorted weights, pairing the extremes and pairing the middle two uniquely minimizes the sum of pair products. Subtract equal positive mass from the two edges and add it to the two better edges to see why a minimum cannot carry a nonnested pair.

An extreme fractional perfect matching consists of isolated unit edges and odd cycles with edge weight 1/2. For completeness, a degree-one vertex forces its edge to be unit and closes that component. Each remaining component has minimum degree two and, at an extreme solution, at most as many edges as vertices (otherwise the degree equations have a nonzero kernel and allow a perturbation). Hence it is a cycle; an even cycle admits an alternating perturbation, and an odd cycle forces halves.

There cannot be a cycle of length at least five in an extreme optimum. Its leftmost vertex a has neighbors b<c; the other edge at c is disjoint from ab and cannot nest inside ab, contradicting the first observation. Thus every odd component is a triangle. For a triangle a<b<c, any disjoint edge must surround its entire [a,c] interval: an edge inside [a,b] cannot be nested with [b,c], and similarly at the other end. A second triangle cannot have all three of its edges surrounding [a,c]. Odd order forces exactly one triangle. The remaining edges all surround it and are nested with one another, so the triangle is central and the unit partners are the claimed reverse ranks. Continuity gives the formula with tied weights.

The odd triangle is an exact correction to reverse pairing, not a diagonal self-match. It also gives a deterministic optimal fractional bank from sorted reciprocals in the same neighborhood. It does not change the universal-cap counterexample, and it does not imply any integer guard optimum.
