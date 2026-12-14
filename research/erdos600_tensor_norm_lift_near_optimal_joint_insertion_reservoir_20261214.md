# Tensor norm lifts: no one-center repair, but an asymptotically full global insertion reservoir

**Theorem (actual page graphs).** Fix q=3^a≥3, let N=q^(3k), and set
```
η_k = ((q³−q+1)^k−1)/(q^(3k)−1).
```
There is an explicit cap-one graph G_k on 3N vertices with 3q^(5k) edges. It blocks all cap-two single-edge insertions, all insertion-only repairs confined to one center, and all old-edge remote centers. Nevertheless, for any fixed b≥2, the maximum insertion-only gain at cap b is
```
3 F_b(N) + O_{q,b}(η_k F_b(N)),
```
where F_b(N) is the maximum edge count on N vertices with every edge in at least one and at most b triangles. In particular, already at cap two it admits an insertion-only gain N^(2−o(1)). The large repair can even preserve cap one. These hosts are not cap-one extremizers.

Weil [independently obtained the synchronized product and the cap-two asymptotic](https://github.com/eliottcassidy2000/math/blob/b02b57ef19eac5f4d928a84e7ab399e89e434e72/research/weil_erdos600_norm_product_zero_page_or_host_20261214.md). The additional estimate here handles every fixed cap, including the range where extra cross-part edges really are eligible.

This uses [Ramanujan's quadratic norm lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md) and the archive's [direct-product page ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/direct-product-page-budget-thinned-fiber-repair.md). The critical distinction is that the *old edge condition* is a conjunction across coordinates, whereas a within-part *zero-codegree certificate* is a disjunction. Taking powers of the graph expands the repair reservoir rather than merely replicating its small vertical cliques.

## 1. Synchronized product, not an independent part product

Use three synchronized parts, each indexed by k copies of V=F_(q²)×F_q. Between consecutive parts use coordinatewise adjacency of the original norm lift. Old degree across a specified other part is q^(2k), so there are 3q^(5k) total old edges. For a cross-part pair there is a unique possible part for its common neighbors. Counts therefore multiply, with factor 1 on an old coordinate edge and q+1 otherwise. It follows that each old edge lies in exactly one triangle, and every cross-part nonedge has at least q+1≥4 old common neighbors. In particular it cannot be inserted at cap two.

For a same-part pair, each of the two possible parts for its old common neighbors yields a product. In a coordinate with equal horizontal coordinates and unequal vertical coordinates the factor is zero on both sides. With distinct horizontal coordinates it is q, and for equal labels it is q². Thus same-part codegree vanishes **exactly when some coordinate is vertically different with its horizontal mark unchanged**; in the other cases codegree is ≥2q^k. Call the within-part zero-codegree graph Z_k. Each x has exactly (q³−q+1)^k labels y (including x itself) with no such certificate: in each coordinate only q−1 choices certify it. Therefore among distinct within-part pairs the nonedge proportion of Z_k is exactly η_k, which decays exponentially in k.

Every old edge has its endpoints in different parts, and every cross-part pair is within distance two. A center cannot therefore be remote from both endpoints. A single-center insertion at cap two could add spokes only within its own part, and there are no old edges within that part. An added star contains no internal triangles and its candidate edges have zero old codegree, so such a move is impossible.

## 2. Same-part upgrades are independent

Assume k is large enough that 2q^k>b, and initially consider b<q+1. Then the codegrees above force every new edge into Z_k in its respective part. The extension to any fixed b is addressed below. On the other hand, for **every** b≥1, any graph on a part using only edges of Z_k and with one to b triangles per edge can be inserted. The three parts can be treated independently: a triangle with one within-part new edge and two old edges would give a common old neighbor at that new edge, contradicting its zero codegree. A triangle using two within-part new edges has all its vertices in that part and hence has three new edges. The old triangles and pages are untouched.

For arbitrary fixed b≥2, cross-part nonedges with a bounded number of bad coordinates may be admissible (and some can have ≥4 but ≤b old pages). They cannot affect the claimed asymptotic. If the cross-part codegree is at most b then at most J=floor(log_(q+1)b) coordinates are bad. From any fixed label in one part there are at most
```
Σ_{j=0}^J binom(k,j) (q³−q²)^j (q²)^(k−j)
  = O_{q,b}(k^J q^(2k))
```
such labels in a different part. The total number of any additionally admissible cross-part insertions is O(k^J q^(5k)), which is o(η_k F_b(N)) by the [all-order Behrend–Ruzsa–Szemerédi bound](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Extremal/RuzsaSzemeredi.html): (q³−q+1)·q³>q^5 and F_b(N)≥N² exp(−O(√log N)). Also a new edge in Z_k that gets no triangle internal to its part must rely on a triangle with at least one cross-part new edge (two old cross-part edges cannot support it). Each cross-part new edge can sponsor at most b such triangles and hence at most b such same-part edges, since a triangle spanning two parts contains at most one same-part edge. In a part, retain only edges appearing in triangles entirely within that part. All retained edges have one to b internal pages and form a cap-b graph; only O_b(k^J q^(5k)) other edges were possible. Thus the upper bound is three times F_b(N) plus a negligible error. At b=2 it is at most three times F₂(N) strictly, with the exact gain given by three independent copies of the restricted optimum on Z_k.

## 3. Near-complete insertion by transporting whole triangles

For any graph H with N vertices and between one and b pages on every edge, map its vertices to Z_k by a uniform random bijection. Each edge lands on a forbidden pair with probability η_k; a triangle with at least one such edge is bad with probability at most 3η_k. Retain the union of the edges of the good triangles. Every retained edge gets at least one triangle and at most b, because the entire result is a subgraph of H. Every edge not retained belongs to at least one bad triangle, so at most three edges per bad triangle are lost. The number of original triangles is at most be(H)/3. Therefore some bijection retains at least (1−3bη_k)e(H).

Take H extremal independently in the three parts. This proves the gain is between 3(1−3bη_k)F_b(N) and 3F_b(N)+o(η_k F_b(N)). At b=1 the same lower construction works. Given H, the favorable labeling can also be found deterministically by conditional expectation: after each partial bijection, the survival probability of any named triangle can be computed by enumerating the remaining placements of its at most three unmapped labels. Choose each next image to avoid decreasing the expected number of surviving triangles; the same edge-loss bound follows. The phenomenon is that a host with no local insertion at all still has an asymptotically full same-order reservoir on each part when moves are organized by whole triangles. This is a structural testbed, not the unrestricted extremal-gap theorem.
