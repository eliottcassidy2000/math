# Extreme Gallai colors have a marked Poisson process

[Gauss's lattice Gumbel law](https://github.com/eliottcassidy2000/math/blob/ed655ded1ce647ff16359687fe81d7036913d442/research/gauss-gallai-palette-lattice-extreme-profile.md) locates the largest load. The same saddle reveals **how many** extreme colors appear and **what they are made of**. Work with Gaussian composition marks only when the limiting triangle fraction a is positive. The unmarked statement includes a=0.

Use the source's parameters N,x,L,a=q/N,u,b (retain their finite values), and set k0=floor(b). Along any subsequence on which a converges and b−k0→δ, counts of colors of load k0+j converge jointly, for any finite set of integers j, to independent Poisson variables of means
```
λ_j=(1−exp(−u_*)) exp(−u_*(j−δ)),
```
where u_* is the limiting tilt. The same conclusion holds with a final disjoint bin of loads ≥k0+J, of mean exp(−u_*(J−δ)). Thus ties are real and should not be removed by continuous smoothing.

For a color at level k0+j write H for its number of weight-two blocks. When a has positive limit, attach the standardized mark
```
(H−a exp(2u)L) / sqrt(L σ²),
σ² = a exp(2u) · (1−a) exp(u) / K''(u).
```
In the limit the Poisson points at every bounded integer level carry independent standard-normal marks. In particular an extreme color is enriched in the weight-two type: it has a exp(2u)L such blocks to leading order, not aL. These counts refer to the tied edge pairs in a triangle shore, not to the number of individual edges.

## Independent bins and local composition

In the independent-Poisson palette write the load as Y=P+2H, where P and H have means (1−a)L+o(1) and aL+o(1). The one-bin tail from the existing saddle proof, differenced at consecutive thresholds, gives t Pr(Y=k0+j)→λ_j for t~x. The multinomial law of independent bins then gives independent Poisson counts in disjoint levels and mark intervals.

To obtain the mark law, tilt by exp(uY). This leaves H conditioned on Y=k unchanged. In the tilted model P and H remain independent Poisson with means μ_1=(1−a)exp(u)L+o(1) and μ_2=a exp(2u)L+o(1). The level k=k0+j differs from μ_1+2μ_2 by O(log L). On the line P=k−2H, the product of the two local Gaussian factors gives, in coordinate h−μ_2, variance
`(1/μ_2+4/μ_1)^(-1)=Lσ²+o(1)`
and a center displacement O(log L)=o(√L). For rigor, apply Stirling uniformly on |h−μ_2|≤A√L for any fixed A and sum a Riemann mesh. The tails of this conditional law are bounded by a constant times the unconditioned tilted H tails: sup_j Pr(P=j)=O(L^(-1/2)) and Pr(Y=k) is of order L^(-1/2). Let A tend to infinity. The order of this conditional composition is therefore independent of the fixed lattice level.

## Preserve the identity of the extreme bins in the coupling

The maximum-only sandwich can be upgraded to a coupling that changes **no** extreme bin, so it also preserves composition. Restrict to the high-probability palette window in the [saddle proof](https://github.com/eliottcassidy2000/math/blob/ed655ded1ce647ff16359687fe81d7036913d442/research/gauss-gallai-palette-lattice-extreme-profile.md). Use its lower and upper Poisson totals for each type on common placement sequences. The expected number of extra items between them is O(N^(2/3)+L)=o(x); with high probability it is at most a fixed multiple of that scale and the totals on each type straddle the fixed totals. With that many named extra items, a union bound over bins and ordered groups of five items shows that no bin gets five extras, since `x ((N^(2/3)+L)/x)^5=o(1)`.

Condition on the totals (in their high-probability bounding ranges) and the target of any one extra item. A bin can only enter, leave, or change an extreme level above k0+J if its lower-bank load is at least k0+J−8. The lower-bank allocations are independent of this target. The source's binomial one-bin upper estimate at this fixed displacement is O(1/x), uniformly in the totals. A union bound over extras is o(1). Thus all extreme bins agree between the independent-Poisson and fixed-total allocations, with their complete initial composition. Finally the triangle corrections from the source also touch no bin above a fixed extreme threshold with high probability, using the same tail bound on the initial loads of every named destination or source and the other triangles. The common marker has weight one and is included in the light allocation. Empty unused labels never reach an extreme level, so forgetting labels does not change this limit.

This refines the [named allocation split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the [bulk monochrome law](https://github.com/eliottcassidy2000/math/blob/d0cb80a6fb5371f252a692c1418f804b31f03bf3/research/gilbreath-gallai-bell-asymptotic-and-monochrome-poisson-law.md): the globally small correction count and the composition of a rare extreme color require different conditionings. The models are abstract repair colorings, not distributions of actual prime runs.
