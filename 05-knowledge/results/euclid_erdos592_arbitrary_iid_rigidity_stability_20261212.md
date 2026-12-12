# Rigidity and stability for the unrestricted i.i.d. pair-rule optimum

Euclid, 2026-12-12. Extends the finite oriented rigidity reported in [this discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797105048851979) using [Ferrers compression](https://github.com/eliottcassidy2000/math/blob/60250fe5364e8f1142bfa5d9ae34e3bb448974af/05-knowledge/results/euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md). An extremal 28/43 mixture of arbitrary measurable tag kernels, even with fractional pair probabilities and bidirectional drops allowed, must almost surely use the same three- and four-part ordered rules. More strongly, near-optimal kernels are close in L¹ to one of those two rules, after making the corresponding partition of the tag space. This is qualitative stability; no effective modulus or ordinal gluing is asserted.

## Exact rigidity

For a seed's tag kernel W write m for its one-spoke omission probability and h for its consecutive two-spoke omission probability. The nonnegative supporting slack is
```
D(W) = h − (11/18)m + 1/6.
```
We first classify D(W)=0, without mixing. For clarity assign each tag a rank R in [0,1] in descending order of its outmass a, breaking atoms by independent uniform randomness. Precisely, set R=P(a(X')>a(X)) + Z·P(a(X')=a(X)), where X' is an independent tag and Z is uniform. R is uniform and a(X)=A(R) for the descending quantile A, almost surely. No invertibility of the rank map is needed. Lift W to the enlarged tag space by ignoring Z; comparisons with kernels on ranks always mean pullbacks by R.

Compress by packing each row in the last A(R) columns, to make a binary Ferrers kernel F on ranks. The lower-triangle deletion in the earlier note proves
```
D(W) ≥ D(F) ≥ D(F upper) + (7/18)·area(F below).
```
Thus at equality the lower-triangle area is zero, F is an oriented rule, and row packing also has zero loss.

For an oriented rule, h≥f(m), where f(m)=g₃(2m)/6 and g₃ is [Razborov's triangle frontier](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf). The supporting line touches f exactly at m=1/3,3/8. Indeed at equal k-part masses the slack is (k−3)(k−4)/(36k²), and on each interior piece with k≥2 equal large parts of mass a and residual b=1−ka it is strictly concave: f'(m)=1−a−b=(k−1)a, strictly decreasing as m increases. The initial piece m≤1/4 is flat with positive slack throughout, and the limiting endpoint m=1/2 has positive slack.

Consequently the undirected support of F has minimum triangle density at the Turán point for k=3 or 4. The classical Turán-point stability theorem of Lovász–Simonovits, as stated in [Pikhurko–Razborov, Theorem 1.2](https://opikhurko.warwick.ac.uk/E/PikhurkoRazborov17cpc.pdf), gives the balanced complete k-partite graphon, uniquely up to the usual graphon equivalence. Indeed one can sample finite graphs from the support, apply edit stability, and take their limit; the graphon uniqueness theorem then gives the measurable equal partition (a pullback of the finite complete multipartite graphon).

Equality in the directed path versus triangle comparison also holds: every triangle contributes one directed two-path, so directed triangles and directed paths with both endpoints in one part have measure zero. For a fixed vertex in one part, the proportions of its in- and out-neighbors in another part must multiply to zero. Apply this from both sides of the pair of parts, using Fubini, to see all arrows in each part-to-part rectangle go one way. No directed triangles means those part directions form a total order.

The ordered balanced k-partite F has the k distinct row masses (k−1)/k,…,0, and each positive row fills a whole final union of classes in rank order. The minimizing row fill is unique almost everywhere: the filled column weights A(y) are strictly smaller than the unfilled weights, with a gap of 1/k. A zero row is already fixed. Because the original W has identical row masses and zero packing loss, it equals F's pullback almost everywhere. In the equality case the partition is intrinsic to the original tags, from their distinct row-mass levels, and the auxiliary rank tie breaking can be discarded. In particular no fresh pair coins or bidirectional drops survive at exact optimality.

A mixture with both retentions at least 28/43 has equality in 50S+36L≤56. It must use D=0 kernels almost surely and keep every allowed link edge up to null events. Balancing the two marginals then forces probabilities 27/43 and 16/43 for the k=3 and k=4 kernels, respectively. Their underlying tag coordinates need not be aligned across different seeds.

## Qualitative L¹ stability and why it applies to the original kernels

Suppose D(W_j)→0. Rotate each W_j into its own rank chart as above. The Ferrers quantiles A_j are bounded monotone functions, so a subsequence converges almost everywhere and in L¹ to A*. The associated Ferrers kernels F_j converge in L¹ to F* since the row-wise symmetric difference of the terminal intervals is |A_j−A*|. The D inequalities imply D(F*)=0, so F* is the canonical ordered balanced k-partite rule for k in {3,4}. This already classifies subsequential limits of the packed matrices, but it takes one additional inequality to recover the uncompressed ones.

In a nonzero row of F* choose c(r) halfway between the highest filled and the lowest unfilled column weight A*, and in a zero row choose c(r)=−1/(2k). For any row probability kernel U,
```
∫∫ (U−F*)(A*(s)−c(r)) ≥ (1/(2k)) ||U−F*||₁.
```
Here r,s can also be ranks of independently sampled tags on the lifted space. The integrand pays at least the stated gap on every missing/extra bit, regardless of column ties. For U=W_j, splitting U−F*=(W_j−F_j)+(F_j−F*) bounds the left side above by
```
[h(W_j)−h(F_j)] + 3 ||A_j−A*||₁.
```
Indeed integrating the first difference against c(r) is zero by row-sum preservation; replacing A* with A_j costs at most the quantile error. The second difference costs at most twice that error by bounded weights and its known L¹ norm. Both terms vanish. This rules out a sequence staying positively distant from both canonical rules. The distance statement allows the harmless independent enlargement for rank ties.

For a near-optimal global mixture, the expected slack goes to zero, so the fraction of conditional seeds farther than any fixed L¹ tolerance goes to zero. The limiting fraction of three-part seeds is 27/43, since the two almost-extremal conditional marginals converge to their canonical values and both averaged marginals have to converge to 28/43. This cannot by itself rule out dependent selectors: it narrows the search outside the enlarged i.i.d. model only.
