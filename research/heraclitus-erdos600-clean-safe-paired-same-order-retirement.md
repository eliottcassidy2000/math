# Erdős #600: paired same-order retirement with zero surviving-edge loss

2026-12-22. The open adjacent-cap gap is stated at [FormalConjectures/ErdosProblems/600.lean](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). Write F_b(n) for the maximum edge count of an n-vertex graph with 1≤book size≤b on every edge. Then the threshold difference in part (i) is F_(b+1)(n)−F_b(n), b=r−1. This extends [the earlier same-order page-clone budget](https://github.com/eliottcassidy2000/math/blob/279000a03b4935c1a51ea08bf3cfe0a8bbb28604/research/ramanujan_erdos600_same_order_page_clone_degree_budget_20261213.md) and [private-page transfer](https://github.com/eliottcassidy2000/math/blob/68f467ba4a5f68363a9d185782d1bd58432eadfa/research/erdos600-same-order-clone-private-page-transfer.md). Neither the general gap nor the ratio conjecture is claimed solved.

## The paired-edge gain

Let G have n vertices, m edges, maximum degree Δ>0, and between 1 and b pages per edge, b≥2. Call v **safe** if it is not the sole page of any edge. Call an edge clean if it lies in no K4. Let m0 count clean edges whose two endpoints are safe.

Construct H by adjoining to G the page-conflict graph: x,y conflict if they are both common neighbors of some old edge. Let D=max degree H. Then
```
D ≤ (1+b(b−1)/2)Δ.
```
Indeed the number of triangles through v is at most b deg(v)/2; each contributes at most b−1 page-conflicts at v.

**Theorem.** G admits a same-order graph of cap b+1 with at least
```
m + 2 floor(ceil(m0/[2(D+1)Δ])/2)
```
edges. Every old edge with both original endpoints surviving stays present (no support cascade).

Proof. Greedily select M clean safe edges with no H-adjacency across distinct selected edges. One chosen edge forbids its endpoints and all their H-neighbors, at most 2(D+1) sites and hence at most 2(D+1)Δ original edges. Thus M≥ceil(m0/[2(D+1)Δ]). Inside an individual selected edge there is no page conflict: if its endpoints were both common neighbors of some edge, the four vertices would form a K4. Thus no page set contains two marked sites, even within the same selected edge.

Use 2k of these edges, k=floor(M/2). Sort by the sums of the original endpoint degrees. Double both endpoints of the top k edges into independent twin pairs, retire both endpoints of the bottom k edges, leaving all others single. Form the weighted blowup by replacing an original edge xy with the full cross block of w_x w_y edges, w∈{0,1,2}. Total vertex count unchanged. Every surviving copy edge has exactly the sum of w_v over its original page set: distinct original endpoints are required for a triangle in an independent blowup. The page count can increase or decrease by at most one. A decrease at an old one-page edge would require that sole page to be a retired site, contradicting safety. Thus all surviving copies have at least one and at most b+1 pages.

Write ε=w−1. The exact edge gain is
```
Σ_v deg_G(v) ε_v + Σ_{xy∈E} ε_x ε_y.
```
The linear sum is nonnegative by sorting. The quadratic sum is exactly 2k: the only original edges within the marked vertices are the chosen 2k edges, and each has equal signs on its endpoints. This provides positive gain even on a regular host, where the old single-victim degree comparison cannot. The order is paid for before counting the gain, not by later isolate padding.

## Consequence for a genuine extremizer sector

If a sequence of cap-b extremizers has bounded Δ/average-degree and a positive fraction of edges clean and safe, then m0/(DΔ) is ≫_b n/Δ. For fixed b, the Ruzsa–Szemerédi o(n²) bound recorded in the source and the bounded degree ratio imply Δ=o(n). Hence the adjacent-cap gap tends to infinity along every such sequence. In particular the entire sector of K4-free, bounded-degree-ratio extremizers with **every edge supported by at least two pages** is closed for part (i). More generally any putative bounded-gap sequence with bounded degree ratio must have m0=O_b(Δ²), a vanishing fraction of its edges.

The remaining cases are real: cap one has no safe nonisolated site; a K4-saturated graph may have no clean edge. The minimum-degree condition is not assumed for arbitrary extremizers. The result does not assert that the closed sector contains any extremizer.

## Concrete check and prior route

On a disjoint union of h copies of K_(2,2,2), every edge is safe and clean and has exactly two pages. Select one edge per component, half as donor pairs and half as retirement pairs. For k=floor(h/2) the resulting graph has exactly 12h+2k edges at order 6h and cap 3; all pages were checked for h=2,…,11. This is a transparent finite positive gain in a regular graph, not an extremal construction. The old one-vertex transfer of a regular graph cannot obtain a positive linear degree gain. Here the sign-marked quadratic term is retained instead.

## Three archival cross-links

- [Moore saturated induced matching exterior spectrum](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef): retains edges and paired endpoint marks versus individual sites. Here the induced matching is taken in an augmented conflict graph so the marked pair produces exactly one quadratic rebate; the Moore spectral bound is not used.
- [March tournament α₂ disjoint odd-cycle geometry](https://github.com/eliottcassidy2000/math/commit/8ce4b5531f729f6c5db0ed3eb16ed1b466c63908): disjointness is not determined by the total number of structures. Here two nonoverlapping edge labels can still conflict through a shared page, motivating H rather than mere ordinary matching.
- [Gilbreath growing-wheel quadratic small-price switching law](https://github.com/eliottcassidy2000/math/commit/d1d6d8e084f6465a508986e4bceb9443a0e8b274): the leading linear ledger does not price the full optimal switching gain. This time the edge count has an exact quadratic discrete remainder, 2k, at fixed order; no fair-color or prime-gap estimate is imported.

Next proof gate: show that many almost-regular extremizers have a positive clean-safe edge fraction, or build a different same-order operation where the unavoidable private-page loss is explicitly repaired. This is a partial result on the actual open problem, not a change of question to a ternary model.
