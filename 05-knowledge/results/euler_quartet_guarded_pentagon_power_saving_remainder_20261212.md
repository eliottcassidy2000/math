# A power-saving remainder for guarded quartet banks

The [sharp 4/5 density proof](euler_tournament_rooted_quartet_optimum_four_fifths_20261212.md) packs pentagons with unanchored sides and anchored diagonals. Let n be the number of nonroot labels, N=binom(n,2), and use iid anchors with probability p=n^(-alpha), alpha=77/377. Then the number of reads can be bounded by **4N/5 + O(n^(2-alpha))**. This is for the transitive fiber and zero noise.

## A rooted centered moment

Condition on a given side ab being unanchored and denote its degree in the 5-uniform pentagon hypergraph by X. The mean D=(n-2)(n-3)(n-4)p^5(1-p)^4 is of order n³p⁵. For fixed even r expand the centered r-th moment. Join two patterns if they share an exposed comparison other than ab. An isolated pattern gives expectation zero. Thus any surviving r-tuple has at most r/2 connected parts.

For a tuple of patterns, expanding each centered factor bounds the expectation of the product in absolute value by 2^r p^e, where e is the number of distinct required anchor edges: each expansion term either keeps a pattern indicator or pays its mean, so the paid anchor powers count every required edge at least once. A contradictory pair of kept requirements contributes zero.

Order patterns in each connected part so each noninitial one overlaps an earlier one in an exposed edge. The initial one costs O(n³p⁵). A new pattern shares at least one of its three nonroot vertices. With two new vertices it adds at least three anchor edges (only two could lie entirely in the two roots plus one old vertex); with one new vertex it adds at least two (the new vertex has anchor degree two); with none it costs O(1). Its contribution to the weighted enumeration is at most O(n²p³) in every case. With c connected parts, division by D^r therefore gives O_r((np²)^(-(r-c))). Since c<=r/2, the normalized moment is O_r((np²)^(-r/2)). Taking a sufficiently large fixed r and a union bound gives uniform degree D(1+O(n^-0.28)) with high probability, since (1-2alpha)/2>0.28.

## Codegrees and quantitative packing

All common-anchor-neighbor counts are O(np²) with high probability by the binomial tail bound and a union bound. If two sides sharing a label a are fixed (ab and ac), the other two vertices of the guarded pentagon must each be common anchor neighbors: one of a,b and the other of a,c, in either order. Their codegree is O(n²p⁴). Two disjoint sides leave one vertex, which needs two specified anchor neighbors, giving O(np²). Thus C=O(n²p⁴) is a uniform codegree cap, and D/C has order np with a suitable numerical choice of the cap.

Apply [Kang–Kühn–Methuku–Osthus, Theorem 7.1](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12792) with k=5, epsilon=2/3 and eta=1/150. Its degree tolerance relative to D has order (C/D)^(1/3), which is larger than n^-0.28. Its codegree bound is a fixed power below D, and the entire vertex set meets its size threshold. The matching misses O(N (D/C)^(-77/300)) comparison vertices, of order n^(2-alpha) since alpha=(1-alpha)*77/300. The anchor count is also O(n^(2-alpha)), and the anchor graph is connected with high probability. Reading four quartets per packed pentagon and a common spanning bank on the anchors and uncovered pairs gives the claimed remainder. This is not an optimal-remainder assertion.
