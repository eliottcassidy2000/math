# Three clean codegree-three panels share one triangle payment

Start with the [single clean panel atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e0c61727fc52c1fa4442641da14dbe60e7c58b06) and the [finite Petersen repair budget](https://github.com/eliottcassidy2000/math/commit/3503f479069e7cba4e6a150c6d4ade9598e74f43). The codegree-three argument can use all three directions simultaneously if we route them in a cycle. This is an undirected cap-two repair; the chosen cyclic order just assigns groups.

## Exact packing

Let x_0,x_1,x_2 be an old triangle in a graph whose every edge is in exactly one triangle. Let A_i be the old neighbors of x_i other than the other two centers. The A_i are disjoint and each induces a matching. For a directed pair i→j, let O_ij⊆A_j be the vertices with exactly two old witnesses in A_i. Define the conflict graph on O_ij by joining two candidates if they share either witness or are adjacent in G. Let α_ij be its independence number (zero if empty).

Delete the central triangle once. Then there is a cap-two repair of net gain at least
`max(α_01+α_12+α_20, α_02+α_21+α_10)−3.`
Indeed choose an independent set in each panel of a fixed cyclic orientation. Inside one panel there are two witnesses per new spoke; distinct spokes neither share the charged old center edge nor form a new triangle with two inserted edges. Across different panels **no two new spokes are incident**, since each target group is used by exactly one center and all groups exclude the centers. A new triangle in panel i→j charges old edges only of types x_i–A_i and A_i–A_j. These types are pairwise disjoint among the three selected directions, so old edges get at most one extra page over the entire move. The deleted edges removed a whole old triangle and left every other old edge covered.

Do not use both directions of one unordered pair in this argument: both can charge the same A_i–A_j edge. The cyclic choice avoids this rather than relying on average codegrees.

## Clean specialization

Suppose all triangle centers and their outer neighbors avoid S, and all positive nonedge codegrees off S are exactly three. A candidate in A_j already has x_j as a common neighbor with x_i, so it has exactly two witnesses in A_i. In the reverse direction the same reasoning shows every witness has exactly two possible candidates. A conflict vertex has at most two witness conflicts and one adjacency conflict, so α_ij≥⌈|A_j|/4⌉. The net gain is therefore at least
`Σ_i ⌈(d(x_i)−2)/4⌉−3`.
In the (115,18,1,3) strongly regular benchmark this gives **at least 9** new net edges, if such a host exists (an edit statement, not an existence result). In the actual 15-vertex Kneser/Petersen-line-complement host, each panel instead has conflict graph C₄. Its exact independence number two makes the same cyclic trade add six and gain three, recovering the known finite 48-edge witness.

A sufficient condition for finding a clean triangle, independent of degree regularity, is `3 Σ_{v∈S∪N(S)} d(v) < 2m`: the forbidden set meets at most half that degree sum in old triangles, whereas there are m/3 old triangles. This condition needs checking on any actual extremal sequence. The current endpoint-cover reduction permits codegrees greater than three, so it does not force clean two-witness panels and the general Erdős #600 gap remains open.
