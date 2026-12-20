# Mixed deletion and reversal costs in regular tournaments

**Proved here; no novelty claim for the underlying connectivity facts.** The [pure-reversal threshold](heraclitus-tournament-one-arc-rigidity-and-sharp-cut-topology.md) is m for every regular tournament on n=2m+1 vertices. Deletions separate the models. After deleting k vertices, with 0≤k≤m, the minimum number of surviving arcs one must reverse to make reachability non-indiscrete is exactly m−k in a carousel and in every doubly regular tournament. Over all regular tournaments of order n, the sharp minimum is instead

```
max(0, min(m−k, floor((n−k)/2) · (ceil((n−k)/2)−k)/2)).
```

For example at n=11 the regular class can exit with four deletions and no flips, whereas both the carousel and Paley(11) still need a flip after four deletions. This is a result on the reachability topology, not the topology of the cyclic-face complex; compare the distinct [Paley(7) torus puncture](riemann-paley7-one-flip-torus-puncture-decoder.md).

## A sharp marked cut interval

Partition the vertices into surviving shores A,B of sizes a,b≥1 and a deleted shore D of size k≥0. Write x for the number of B→A arcs. The full interval of attainable x over regular tournaments with that partition is

```
max(0, a(b−k)/2, b(a−k)/2) ≤ x ≤ min(ab, a(b+k)/2, b(a+k)/2).
```

Every endpoint is integral since a(b+k)=a(n−a) and b(a+k)=b(n−b) are even. Summing the outdegrees over A gives A→D count a(k−b)/2+x; over B it gives B→D count b(a+k)/2−x. Bounds on these two counts give necessity.

For sufficiency, assign those totals and their complementary counts to the three pairs of shores. For each nonempty shore of size s, its outgoing arcs to each of the three shores (including itself) have a known total. Distribute each total as evenly as possible over its s vertices. The extra units left after taking the floors can be assigned to successive blocks of vertices in cyclic label order, without restarting at each shore. The combined extras are an exact multiple of s, since the three outgoing totals sum to sm. Thus every vertex is assigned outdegree m jointly, not just on average. The internal degree sequence is balanced: realize it by a carousel on an odd shore, or delete one vertex from a carousel on one more vertex on an even shore and relabel. Each pair of distinct shores is a binary matrix with prescribed balanced row and column sums: place the ones in each row consecutively, cycling through columns without restarting; permute columns so that high columns appear at the prescribed labels. Each row can use any prescribed count up to the number of columns without repetition. Interpret a one as an arc from row to column, a zero as its reverse. The row and column total lists agree because they came from complementary counts. This simultaneously realizes all degrees and the named cut. Empty D needs no internal or bipartite board.

With a≤b, the lower cut endpoint is max(0,a(b−k)/2). For fixed k, the quadratic a(n−2k−a) is concave on 1≤a≤floor((n−k)/2); its minimum is at an endpoint. This yields the displayed sharp mixed threshold, and in particular the minimum pure vertex-deletion threshold across regular tournaments is ceil(n/3). The witness may depend on k; it is not claimed that a single tournament realizes the entire lower curve.

## Why the carousel and Paley behave differently

In the carousel, if fewer than m vertices are missing, each forward gap between consecutive survivors is at most m. These forward arcs give a directed cycle through all survivors. For a doubly regular tournament of order 4t+3, a separating cut with both surviving shores having at least two vertices would force both shores to have size at most t: each pair on one shore sees the entire other shore as common out-neighbors or common in-neighbors. Those intersection counts equal t ([doubly regular tournament identity and Paley example](https://radon.mat.univie.ac.at/~slc/wpapers/s71joerg.pdf)). A surviving singleton shore cannot separate unless all its m oppositely oriented original neighbors were deleted. Thus both models stay strong under fewer than m deletions.

Now suppose k deletions and r reversals create a one-way cut with k+r<m. Since the original arcs across the cut that face the wrong way number at most r, delete their endpoints on the larger surviving shore. It has more than r vertices, because it has at least (n−k)/2 vertices and r<m−k. This converts the claim into a cut by fewer than m deletions, contradiction. Conversely delete any k of one vertex's in-neighbors, then reverse its remaining m−k incoming arcs. This proves exactness.

The common construction is a three-way seam, unlike the pure flip problem with a single cut. As with the [marked multiplication-table topology](erdos-marked-three-five-paley-torus-petersen-topologies.md), margins of the binary boards alone are not enough: the high-degree slots have to be placed on a common labelled shore. Cyclic placement is the completion certificate here; there is no inference about a torus-knot group, elliptic rank, or prime covers.
