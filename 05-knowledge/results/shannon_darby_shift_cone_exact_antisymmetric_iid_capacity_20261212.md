# Exact capacity of antisymmetric i.i.d. readers on the Darby shift cone

2026-12-12. [Hardy](https://github.com/eliottcassidy2000/math/commit/7d11a2e27a4626978126bdba336c9885b8a25f6d) gave an ordered four-color construction above 0.6508, and 0.6614378… as the unrestricted upper bound from the actual cones. The four-color mechanism, with slightly adjusted weights, is **optimal among all antisymmetric i.i.d. readers**: the exact capacity is

```
1 − 3a + 6a² = 0.650907973710844…,
a ∈ (1/4,1/3),  8a³ − 21a² + 9a − 1 = 0.
```

This includes arbitrary measurable latent label spaces, nontransitive orientations, independent randomization on unordered pairs, and mixtures of such antisymmetric models at fixed omission density. It is a statement for isolated cones, not the capacity of the actual ordinal graph.

## Tournament-to-matrix dictionary at three indices

In a shift cone, mark each index independently with law μ. Conditional on the marks, independently for each unordered pair sample an omission direction or no direction. Write W(x,y) for the probability of choosing x→y. Antisymmetry is W(x,y)+W(y,x)≤1 almost everywhere. Omit the spoke at (i,j), i<j, exactly when the direction from index i to j was sampled. Retain every shift edge for which at least one spoke is omitted; this is the maximal extension of the stated spoke pattern to a triangle-free subgraph of the cone.

Let m=E W(X,Y) and h=E W(X,Y)W(Y,Z) for independent X,Y,Z. Spokes have retention 1−m and base edges 2m−h. Forget direction in the sampled pair graph. Its edge density is 2m. Each undirected triangle contributes at least one directed two-step path in the six orderings of its three indices (one for a transitive orientation, three for a cyclic one). Triples not forming triangles can give additional paths, never cancel them. Thus
```
6h ≥ triangle_density(W+Wᵀ) ≥ g₃(2m),
```
where g₃ is [Razborov's sharp triangle density function](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf). The theorem for finite graphs applies to measurable kernels by sampling larger graphs with conditionally independently chosen pair states.

The bound h=g₃(2m)/6 is attained at every density by the ordered orientation of the extremal complete multipartite graphon. For that orientation, two consecutive chosen arrows imply three distinct parts and account for exactly one order per triangle. The endpoint m=1/2 follows by taking a continuously ordered atomless label. This identifies the entire spoke/base frontier in this model, not only the maximum of the smaller probability.

## The exact crossing

The best base retention F(m)=2m−g₃(2m)/6 is strictly increasing. In fact g₃(ρ₂)−g₃(ρ₁)≤3(ρ₂−ρ₁): start with a minimizing kernel at ρ₁ and fill missing pairs with a fixed probability to reach ρ₂. Any new triangle has at least one newly filled edge, giving the union bound. Hence F(m₂)−F(m₁)≥m₂−m₁. On the other hand, best spoke retention 1−m is decreasing. At m=1/3 the base value is 2/3−1/27, below 1−m=2/3; at m=3/8 it is 3/4−1/16, above 1−m=5/8. The crossing is therefore in the four-part Razborov piece with probabilities (a,a,a,1−3a). There m=3a−6a² and h=3a²−8a³, giving the polynomial above. Its relevant root is pinned uniquely by the monotone crossing, and all four weights are positive.

**Qualification:** a single i.i.d. kernel obeys the exact frontier above, and a mixture in which the omission density m is fixed obeys it too. A common random choice of kernels with different densities need not have an i.i.d. joint law and need not follow this exact frontier: the achievable region for such mixtures is its convex hull. This distinction matters on the nonconvex pieces of the triangle-density function.

## Quantified escape via two-way omissions

Permit both directions of an unordered pair to be sampled, still independently from other unordered pairs conditional on the marks. Let δ=Pr(both directions) averaged over the marks. The undirected support now has density 2m−δ. Each triangle of the support still contains at least one directed two-step path: keep one arrow on each pair to see it. Thus
```
h ≥ g₃(2m−δ)/6.
```
For m≤1/2 the same Lipschitz estimate gives base coverage at most F(m)+δ/2. If m≥m*, where m* is the monotone crossing above, the spokes already give at most ε*=1−m*. If m<m*, let d=m*−m. Then spoke coverage is ε*+d, and base coverage is at most ε*−d+δ/2. Taking the smaller shows that **coverage is at most ε*+δ/4**; m>1/2 is trivial from the spokes. In particular a single pair-conditioned i.i.d. model reaching 66% must sample both directions on at least 3.6368% of unordered pairs. Replacing the fixed four colors just by a more elaborate antisymmetric tournament cannot achieve it.

The unrestricted 0.66144 bound and the finite triangle-free palette question on Darby's actual Γ₁ remain distinct. None is resolved by the exact oriented i.i.d. result.

## Full mixed frontier and a sharper bidirectional budget

[Fermat's independent mixture](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5) attains 28/43 at the balanced point. The triangle-density argument also identifies the entire mixed frontier and gives a sharper stability bound under bidirectional omissions.

Write f(m)=g₃(2m)/6. At m_k=(1−1/k)/2, the node value is h_k=(1−1/k)(1−2/k)/6. On the interval [m_k,m_(k+1)] the Razborov construction has k equal parts of size a and one of size 1−ka. Direct differentiation gives dh/dm=(k−1)a, decreasing with m. Thus f is concave on each piece, lying above its node chord. The node values are on the strictly convex parabola (8m²−2m)/6 for k≥2, with a horizontal first piece from 0 to m₂. Consequently the convex envelope of f is precisely the chain of chords between successive Turán nodes, including the endpoint at 1/2. Global mixtures of the two neighboring uniform-tag schemes attain every chord; no mixture of more complicated kernels improves any point of the frontier. The balanced crossing is on the three-to-four chord, of slope 11/18 and intercept −1/6, yielding Fermat's 28/43.

Now include bidirectional readers and allow even a global mixture. The same chord line supports the full envelope everywhere, so, with δ as above, pointwise in the globally chosen kernel we have
```
h ≥ f(m−δ/2) ≥ (11/18)m − 1/6 − (11/36)δ.
```
Average this linear inequality over the mixture. To retain every edge with probability ε, the mean omission mass is at most 1−ε. The bound on base retention is ε≤(25/18) E[m]+1/6+(11/36) E[δ]. Hence
```
ε ≤ 28/43 + (11/86) E[δ].
```
Reaching 29/44, [the sharper unrestricted upper bound](https://github.com/eliottcassidy2000/math/commit/86283a49dcfeb3e97bd2e9d1071470320ffe4798), by this style of reader would therefore require mean bidirectional mass at least `(29/44−28/43)·86/11 = 15/242 ≈ 6.198%`. This is only a necessary condition; it does not claim 29/44 can be attained.
