# An explicit gap below 28/43 for Darby: cubic-root Ferrers stability

Euclid, 2026-12-12. **Darby's full-information triangle-free edge retention capacity is at most 28/43 − 10^−31.** This small, deliberately conservative numerical gap makes the [simultaneous sink-fan strict obstruction](https://github.com/eliottcassidy2000/math/blob/0c0cffc896bb13c77faafb4755a057185f9f4dfd/05-knowledge/results/euclid_erdos592_simultaneous_sink_fans_strict_capacity_drop_20261212.md) quantitative. The main result is a cubic-root stability inequality for arbitrary probability kernels, proved by clustering the complement and then orienting its balanced parts. It addresses [Gauss's stable tent test](https://github.com/eliottcassidy2000/math/blob/bbfe1c92776df141b8e291424a238e0caab6ceb2/05-knowledge/results/gauss_erdos592_nested_fan_sharp_rate_tv_and_stable_tent_20261212.md) and [Riemann's quantified overlap target](https://github.com/eliottcassidy2000/math/blob/886d96653d15225fbcd519e42cc183c643d8d023/05-knowledge/results/riemann_erdos592_quantitative_stability_to_overlap_capacity_20261212.md) by a different route. This bounds a random retention problem, not the ordinal partition problem #592.

## 1. Quantitative kernel lemma

For a probability kernel W on i.i.d. tags, write m=E W(x,y), h=E W(x,y)W(y,z) and
```
D = h − (11/18)m + 1/6 ≥ 0.
```
There is an ordered balanced three- or four-part 0/1 kernel C with
```
||W−C||_1 ≤ 4·10^6 D^(1/3).
```
The construction may enlarge the tag space by independent tie breaking, which does not change W. The D=0 case is the [rigidity theorem](https://github.com/eliottcassidy2000/math/blob/eab04023028814a0685fb775024771af67db9217/05-knowledge/results/euclid_erdos592_arbitrary_iid_rigidity_stability_20261212.md). Set t=D^(1/3); for t≥1/(4·10^6), distance at most 1 suffices.

Sort by decreasing outmass with a uniform rank, fill each row to the right, then remove all entries below the diagonal as in the [Ferrers compression proof](https://github.com/eliottcassidy2000/math/blob/60250fe5364e8f1142bfa5d9ae34e3bb448974af/05-knowledge/results/euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md). Write F for the packed board and V for its upper half. D(V)≤D, the back area of F is at most (18/7)D, and h(W)−h(F)≤D. The oriented kernel V is transitive in the sense that x→y→z implies x→z, because each row is a terminal interval and V points forward in the rank coordinate. Its underlying undirected graphon U has edge density p=2m_V and triangle density τ=6h_V.

### The two Turán densities and open wedges

Let f(m)=g₃(2m)/6, using [Razborov's triangle density theorem](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf). Put ℓ(m)=11m/18−1/6. Then f(m_V)−ℓ(m_V)≤D. On the middle segment [1/3,3/8], f''≤−2 in the interior: with three equal masses a and residual b, f'=2a and dm/da=3(b−a) with a−b≤1/3. Thus f−ℓ≥(m−1/3)(3/8−m) there. To the left, f lies above the 2-to-3 chord of slope 4/9 (and above its extension to smaller m); to the right it lies above the extended 4-to-5 chord of slope 7/10. For the latter statement use concavity within each consecutive multipartite piece and the increasing chord slopes of the uniform knot values f(m)=m(4m−1)/3. Consequently |m_V−m₀|≤48D for m₀=1/3 or 3/8. Let k=3 or 4 be the corresponding part count, and q=1/k.

Let J=1−U. Its open-wedge density ω is the probability of J(x,y)=J(x,z)=1, J(y,z)=0. If d_U is U's degree function, direct expansion gives the Goodman defect identity
```
τ − 2p² + p = ω + 2 Var(d_U).
```
Indeed a U-edge contributes its common-neighbor mass minus d_U(x)+d_U(y) plus 1, exactly the mass adjacent to neither endpoint. At m₀ we have 6ℓ(m₀)=2(2m₀)²−2m₀. Since m↦6ℓ(m)−8m²+2m is 6-Lipschitz on [0,1/2], it follows that ω≤294D and Var(d_U)≤147D.

### Cluster the complement, balance, orient

Take threshold b=17t. In the remaining tag set, if its J-edge mass is at most b, erase those edges and stop. Otherwise tags of remaining degree at least b/2 have measure at least b/2. Pick one of those pivots x, make its remaining neighbors a clique, and disconnect that clique from the remaining complement. The cost is the missing ordered pairs among the neighbors plus twice the J-edges from the neighbors to the nonneighbors. Integrated over pivots, this cost is at most 3ω: the first term counts the open wedges centered at x and the other terms count them with x an endpoint. Thus some high-degree pivot has cost ≤7ω/b (using 7 rather than 6 avoids an attainment issue). Each step removes at least b/2 of the measure. The resulting equivalence-classes graphon, with any leftover independent, has error at most b+14ω/b²≤32t. This argument uses neighborhoods of the original J restricted to the yet-unused set; no updated edges contribute to the pivot integral.

The class degree is its mass w; leftover points have class degree zero. Its degree differs from q on average by at most
```
η₀ = 32t + sqrt(147D) + 96D ≤ 33t.
```
Thus all parts of mass <q/2, plus the leftover, have total mass ≤2η₀/q. For the large parts the sum of |w−q| is ≤2η₀/q. The number L of large parts satisfies |Lq−1|≤4η₀/q<q/2, so L=k. Rebalance by changing tags on a set of mass at most 4η₀/q. The final symmetric complement partition has L¹ error at most B=32t+8η₀/q≤1088t.

Orient the cross-part edges by increasing rank to make G, so ||V−G||₁≤B. Because V is transitive, the induced directed two-step path density of G is at most 3B, by telescoping the three factors in its indicator. For a pair of parts, let p_ij be the probability their independent tags point from i to j in G. For a Bernoulli comparison on two independent tags, variance decomposition gives
```
p_ij(1−p_ij) ≤ E Var(comparison | first tag) + E Var(comparison | second tag).
```
This follows by orthogonal projection onto the two independent single-coordinate spaces (or by Efron–Stein). The two conditional variance terms, multiplied by q³, are exactly the induced two-step path masses with both ends in the same part and center in the other. Since min(p_ij,1−p_ij)≤2p_ij(1−p_ij), replacing all cross directions by their part-pair majorities costs at most (4/q)·3B, including both orientations of each edited cell. The resulting H satisfies ||V−H||₁≤49B≤53,312t. A cyclic triple of parts would give directed-cycle density at least 3q³≥3/64, but V has zero and H's is at most 3·53,312t<3/64. Thus H has a total part order.

### Transfer the edit bound back to the uncompressed kernel

The outmass functions of F and H differ in L¹ by at most (18/7)D+53,312t. Sorting both outmass distributions cannot increase this L¹ transport cost (integrate differences of their upper-level-set probabilities). Hence the descending rank quantile A of W differs from the canonical ordered balanced k-part quantile A* by α≤54,000t.

Take C to be the canonical k-part rule on those consecutive equal rank blocks, pulled back to the enlarged tag space. For each row choose the midpoint between the cheapest excluded and the most expensive included weights A*; for a zero row use −1/(2k). Call this threshold c(x). In each changed cell the sign of W−C agrees with that of A*(y)−c(x), and the gap is at least 1/(2k). Therefore
```
(1/(2k)) ||W−C||₁ ≤ ∫(W−C)(A*(y)−c(x)) ≤ D + 3α.
```
For the upper inequality first compare W to F, where row masses agree, so c cancels; replacing A* by A costs ≤α and the row packing loss is ≤D. The F−C term costs ≤2α, since both are filled terminal intervals. Thus ||W−C||₁≤8(D+162,000t)≤4·10⁶t, as claimed. Selection across seeds is measurable: choose k by the closer m₀ for V (break ties deterministically), use canonical rank blocks, and choose k=3 above the trivial cutoff. Internal pivots in the proof are just existence witnesses for the quantiles, not needed in that selection.

## 2. Numerical gap via the synchronized overlap

Assume all the simultaneous nested host diagrams admit coverage e−δ, e=28/43. Apply the [same synchronized thinning and representation](https://github.com/eliottcassidy2000/math/blob/0c0cffc896bb13c77faafb4755a057185f9f4dfd/05-knowledge/results/euclid_erdos592_simultaneous_sink_fans_strict_capacity_drop_20261212.md), preserving the marked outer-link/inner-spoke identifications. In either ordinary chart, the averaged spoke retention S and allowed link retention L are both ≥e−δ. Since 50S+36L=56−36 E D, E D≤(86/36)δ≤3δ. The kernel lemma and Jensen give a mean coupling error per ordinary spoke
```
η = 4·10⁶ (3δ)^(1/3).
```
This error is on the same enlarged tags, so it applies even when a special mark correlates with the inner seed. Replace the ordinary kernels by their rounded canonical rules using a common uniform pair coin on each comparison.

Let r be the four-part frequency in the rounded outer law. Its averaged marginals are S_C=2/3−r/24, L_C=17/27+(25/432)r. Their errors against the original S and L are at most η and 2η. Hence |r−16/43|≤35(δ+η). For the old shared fan, actual link bits may delete additional edges beyond the allowed union: their extra deletion probability is at most (43/18)δ, because 50S+36L≤56 and actual retention is ≥e−δ. Coupling the outer fan to its rounded version costs per bit at most 2η+(43/18)δ. Apply this to finite empirical averages of the fan's omission bits, followed by their limits; Q₃ is 1-Lipschitz. Correcting the outer regime weights as well gives
```
E Q₃(R) ≤ 25/86 + 2η + (43/18)δ + 35(δ+η).
```
Here 25/86 is the exact canonical fan expectation from the preceding sink-fan proof. No independence of the original outer link deletions is assumed.

In the attached cone the special-spoke parameter R is the same empirical rate. Conditional on its seed, with the rounded ordinary tags, the mixed contribution E[Y(1−Z)] is at most Q₃(R)+η after averaging, because Q₄≤Q₃. The unrounded ordinary omission mass is at most 15/43+δ. Therefore the marked link's permitted retention is at most 55/86+40δ+38η, yet has to be at least 56/86−δ. Thus
```
1/86 ≤ 41δ + 38η.
```
For δ=10^−31, (3δ)^(1/3)<7·10^−11, and the right side is less than 0.010641<1/86. This contradiction proves the claimed global upper bound (indeed some finite nested host already fails it). The chosen constants were intentionally kept simple; no sharpness at this numerical scale is suggested.

## Exact constant check

All large numeric constants in the argument are inequalities, not floating-point estimates. For example with scaled t=1/(4·10^6), the worst cycle bound and final gap check are:
```js
if (3n*53312n*64n >= 3n*4000000n) throw Error("cycle margin");
if (3n*10n**2n >= 7n**3n) throw Error("cube bound");
const den=10n**31n;
const rhs=41n + 38n*4000000n*7n*10n**20n;
if (86n*rhs >= den) throw Error("final capacity inequality");
console.log("explicit gap verified");
```
Use the actual nested-host replay at the linked proof for the graph, not these arithmetic checks.
