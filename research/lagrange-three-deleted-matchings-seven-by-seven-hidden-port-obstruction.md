# A seven-by-seven hidden obstruction with three deleted perfect matchings

This answers the boundary question after [the two-matching theorem](https://github.com/eliottcassidy2000/each-problem/commit/4cff549b11fda1084f47ad9d7d0edb4dede0d0c8). Two 14-site crossing blocks have identical full neighborhoods at all three marked ports, but only one admits an exact port metric. Their missing graphs are simple cubic bipartite, so the three deleted perfect matchings can be chosen pairwise edge-disjoint. No claim of least order is made here.

Use left and right indices 0,…,6, and mark left a0,a1 and right b0. Give the seven rows of the **missing-edge** graph as follows:

    a0: 0,2,3
    a1: 1,2,3
    a2: 0,1,2
    a3: 0,1,3
    a4: 4,5,6
    a5: 4,5,6
    a6: 4,5,6

Each row and column has degree three. A cubic bipartite graph decomposes into three perfect matchings by Hall's theorem and deletion. Form the second missing graph by the 2-switch removing the missing edges a2 b1 and a4 b4 and inserting a2 b4 and a4 b1. All four affected endpoints are unmarked. Thus even the completely named port neighborhoods agree.

In both crossing graphs, each same-shore pair has distance two since its union of missing neighborhoods has size at most six. Missing cross pairs have distance three: each endpoint has four neighbors, and the respective two neighbor sets cannot be completely nonadjacent (each site has only three nonneighbors); an edge between them gives the geodesic.

## Positive graph: four cut names

Take distinct unit coordinate sets U,V,W,Z. Assign a0=U, a1=V, a2=a3=Z, other left vertices=W. Assign b0=V∪W, b1=U∪W, b2=b3=W∪Z, and b4,b5,b6=empty. Then all crossing edges have Hamming length one. In particular b1 is not adjacent to a2 or a3, while both are required to have distance three from b0. The distances from a0,a1,b0 agree exactly with the graph geometry, so this is an exact port metric.

## After the hidden switch: no cut metric is possible

Orient cut coordinates relative to b5, which remains a common neighbor of a0,a1,a2. The sets of the first two marked ports must be disjoint units U,V, since both have distance one from b5 and distance two from each other. The set for a2 has mass one and is disjoint from both U,V.

The marked b0 has mass two in this representation, since its same-shore distance from b5 is exact. Its missing edge to a0 and its actual edge to a1 force its set to be V∪W for an exterior unit W. Since b0 misses a2, the set of a2 must also be disjoint from W.

The old b1 is unmarked, but its opposite-shore marked distances are three to a1 and one to a0. Its norm is at most two by its same-shore graph distance to b5, so these two distances force b1=U∪W' for an exterior unit W'. Its exact distance two to the marked b0 then gives W'=W. The switch makes a2 b1 an actual crossing edge, yet their cut distance is now three. This contradiction does not require a bulk distortion bound.

In missing-graph language the obstruction is the loss of a single link between a second missing neighbor c of the marked right port b0 and the oppositely exclusive right vertex b1; all named port incidence stays put. This is precisely the hidden-edge mechanism behind the [mixed three-port argument](https://github.com/eliottcassidy2000/math/commit/3c1d70e34378a0138961f4587ae2d913c74daa08), now realized with simple 3-regular deleted graph rather than overlapping two matchings. The [all-double-matching classification](https://github.com/eliottcassidy2000/math/commit/b7f7cb4fa1de5080f0f5950b0057500330fdf520) is a separate result.

Historical lenses: [two-ended stress supplement](https://github.com/eliottcassidy2000/math/commit/40e11b1d140c3683ac8cd1a5b0c2c67ccaf9fc48), [adjacent-arc Fourier components](https://github.com/eliottcassidy2000/math/blob/931085e7cb3d1b7dfacbc5ed8ae0fd7c1766a05b/05-knowledge/results/fourier_exact_coefficients.out), and [the six-cycle port geometry](https://github.com/eliottcassidy2000/each-problem/commit/ec437196ce1447a097d6cc588915893c9fc51ee8). The counterexample concerns the marked local metric, not the weighted Erdős bound itself.
