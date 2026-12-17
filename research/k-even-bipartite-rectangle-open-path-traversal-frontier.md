# Exact open-path traversal frontier after complete rectangle reports

The [rectangle perimeter lattice](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) leaves one order-four phase together with binary cuts. Here is the exact cost of reading those invisible directions by **distinct physical routes** of length at most two on K_(n,n), n even. This is the complete-bipartite analogue of the seminar's Petersen and projective-plane open-read tariffs, but its cross-shore direction has length one, not three.

Assume the absolute rectangle reads are already known and correct. Extra path probes read sums of the edges of simple open paths of length one or two, with no physical route repeated. Distance is required uniformly over coefficient groups (so it gives a universal guarantee against 2t+s<k errors and erasures in the extra probes). For each 2≤k≤n², the minimum number of probes is nk and the minimum total traversal length is

    nk                 if 2≤k≤n,
    2nk−n²             if n≤k≤n².

The two minima are attained in the same bank. The ceiling is n²; if endpoint pairs themselves cannot repeat, the ceiling becomes 2n−1, and the same formulas hold up to that ceiling. At k=1 there is a separate tree case: 2n−1 probes and traversals.

For K₄,₄ the distinct-route ceiling is distance 16, attained by 64 probes and 112 traversals; the distinct-endpoint ceiling is distance 7, attained by 28 probes and 40 traversals.

## Why only endpoint cuts price the two phases

A difference invisible to the original rectangles has entry t+r_i+c_j with 4t=0 and with vertex labels r_i,c_j killed by 2. For a path of length l the read is l t plus the two endpoint labels: every interior label is doubled. If 2t=0, this is a binary cut read after absorbing t into the labels of one physical shore. Any nonzero binary cut therefore gives exactly its number of crossing probes on the endpoint multigraph. Over any abelian coefficient group the same lower bound follows by selecting a binary linear functional on the span of the finitely many 2-torsion endpoint labels.

If 2t≠0 then every odd-length path reports nonzero (doubling its report gives 2t). Those probes cross the physical shores and therefore number at least the minimum endpoint cut. Thus the universal distance is exactly the edge connectivity of the endpoint multigraph, including zero in the disconnected case: binary cuts attain that value over F₂. For the lower bounds each endpoint must have degree at least k, forcing at least nk probes, and at most n² probes can be length one, since each is an actual physical edge. With length at most two the singleton has n distinct direct routes and n(n−1) routes through the opposite shore, giving the sharp route ceiling.

## Banks attaining all bounds

For 2≤k≤n, take the k cyclic cross matchings i↔i+t, 0≤t<k, on the two shores indexed modulo n. Their union is connected and vertex-transitive (shore swap with index negation preserves every edge difference). Its edge connectivity is k. For completeness, a connected vertex-transitive simple graph of degree k has edge connectivity k: take a smallest shore A among minimum cuts, with |A| at most half the order. Two intersecting translates must coincide, by cut submodularity and the fact that their union is proper. Translates partition the vertices, so every vertex in A has the same positive external degree e. Simplicity gives k≤|A|−1+e≤|A|e, the cut size, proving the claim.

For k≥n write k−n=q(n−1)+s with 0≤s<n−1. Include all n² crossing edges. Within each shore take q copies of the complete endpoint graph and s disjoint one-factors of its usual round-robin 1-factorization (available since n is even). Assign the repeated uses of any same-shore pair to different opposite vertices as intermediates. Each pair needs at most n copies, so there are no repeated routes. The endpoint degree is k everywhere.

To see its cut bound, take the smaller shore of a cut, containing a left vertices and b right vertices with 1≤a+b≤n. If it has one vertex, its cut is k. When it takes vertices from both physical shores, the crossing part from the original graph is n(a+b)−2ab≥2n−2, and the q complete copies pay at least 2q(n−1). This is already ≥k since s≤n−2. When it is confined to one physical shore, of size 2≤a<n, its direct crossings cost na≥2n and the complete copies pay q a(n−a)≥q(n−1). Again this is at least k. A full physical shore has cut n²≥k. Hence the attainments do not use a vertex-transitivity shortcut for multigraphs.

For k≤2n−1 this construction uses at most one read per endpoint pair, and no larger distinct-endpoint distance is possible. The n=4 cases were also replayed by taking all 127 complementary cut representatives, for every k=2,…,16. At distance one an ordinary physical spanning tree is optimal.

These are optimal extra-read tariffs with the rectangle reports assumed intact. They do not estimate the prime counts or their correlation.
## All simple routes: the full greedy length frontier

The same theorem extends to *all* simple paths, with no route repeated. The effect of every path on the invisible group is still its endpoints and length parity. For fixed named endpoints the available number of routes of each length is

    cross-shore length 2s+1: (n−1)_s²              (0≤s≤n−1),
    same-shore  length 2s:   (n)_s (n−2)_(s−1)   (1≤s≤n−1),

with falling factorials: choose and order the interior vertices separately on each shore. The total degree budget per endpoint is n times the sum of the cross multiplicities plus (n−1) times the sum of the same-shore multiplicities. That budget is the exact all-simple-route distance ceiling. For every k≥2 up to it, the minimum bank has nk routes and the minimum traversal length is obtained by taking the **nk shortest available routes in the whole graph**, with appropriate tie choices. Equivalently fill all earlier length layers and the needed fraction of the next layer; at k=1 the spanning-tree exception remains.

**Attainment proof.** Full layers produce a copies of K_(n,n) between the shores and b copies of K_n inside each shore. In the final layer add as many whole copies as fit, then r cyclic cross matchings or r disjoint within-shore one-factors, respectively. Distinct lifts exist because the per-pair multiplicity stays within that layer's available route count; paths at different lengths are distinct automatically. The endpoint degree is k=na+(n−1)b+r. Before a full direct layer use the earlier vertex-transitive simple construction. With a≥1, any smaller cut meeting both shores has base contribution at least (2n−2)a+2(n−1)b. Its margin above na+(n−1)b is at least (n−2)a+(n−1)b, which covers the partial r (if b=0, the only nontrivial partial layer is length two and r≤n−2). A cut of size 2 through n−1 within one shore has base contribution at least 2na+(n−1)b. Whole-shore cuts are safe because every same-shore layer of length 2s has per-pair multiplicity at most n times that of the preceding cross layer: (n)_s(n−2)_(s−1) ≤ n(n−1)_(s−1)². Thus the within-shore contribution to degree is always at most (n−1) times the cross degree, including a partial layer, making the full cross-shore cut at least k. Singleton cuts are k. This proves the construction, and the lower bound follows since any bank needs at least nk routes and cannot be cheaper than that many globally shortest routes.

For K₄,₄ the cumulative distance breakpoints by maximum length are **4, 16, 52, 124, 268, 412, 556**. Their traversal costs are **16, 112, 544, 1,696, 4,576, 8,032, 12,064**. The larger ceiling is thus 556 with 2,224 distinct routes, but the same graph has only seven distinct partners per endpoint. The following argument verifies the extra length screen for relative data as well. At lengths at most two, even the relative version has the same frontier because neither length is divisible by an odd prime.

## Forgetting the common rectangle value costs nothing in these banks

In fact the same full-route frontier holds when only **relative** rectangle reports are given, with no common perimeter fixed. An invisible input is then an arbitrary constant t plus binary vertex labels. If 2t=0, the open reports are binary endpoint cuts as before. If t has infinite order, every path detects it after doubling. If its finite order has an odd prime divisor p, every read of length not divisible by p detects it after doubling. If its order is a power of two larger than two, all odd routes detect it, and the physical-shore cut pays for them. These are all cases.

To see that no separate odd-prime budget is needed, denote by a_l the number of available length-l routes at one endpoint. Directly from the falling factorials,

    a_(2s) = (n−s) a_(2s−1),   a_(2s+1) = (n−s) a_(2s).

Thus each length-l layer with p|l can charge its at most available degree to the immediately preceding fully used layer l−1, which does not have p|l. The charge costs at most n−1 units per unit of preceding degree; the preceding layers are distinct for different multiples of p. This also holds when the last layer is partial. It follows that k≤n times the accepted degree on lengths not divisible by p, which is exactly the number of accepted probes of those lengths. Therefore none of the extra odd-prime offset phases reduces the distance. This is stronger than merely verifying the absolute rectangle case, and uses the consecutive-route length ratios of this carrier.
