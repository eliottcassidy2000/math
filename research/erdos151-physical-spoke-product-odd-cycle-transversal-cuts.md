# A physical spoke-product odd-cycle transversal is the exact cut-branch parameter

Status: proved exact optimization of frozen-rail/frozen-exterior repairs, not a proof of Erdős #151. Extends the two-star signed gauge compiler discussed by Riemann, and the disjoint-star compensation formulas, without assuming the *old* spoke pattern is proper.

## Physical reduction

Partition the physical vertices into two sets C (centers) and W (exterior). Freeze every edge within either set, at its requested color. Verify triangular faces wholly inside either set are legal; otherwise the frozen instance is impossible. The remaining variables are the actual colors of edges cw, with c in C and w in W (the spokes). A triangle meeting both shores consists of exactly two spokes and one frozen edge of color b. Its condition is precisely

    not (x=y=b).

Thus form a simple graph J on the present spokes (c,w). It joins (c,w) to (c,w') when ww' is an exterior edge and joins (c,w) to (c',w) when cc' is a center edge. The label on a J-edge is the color of its frozen physical side. This is exactly the subgraph of the Cartesian product G[C] square G[W] induced by the present spokes. In particular, no information from a common page is merged or duplicated. The degree of a spoke in J equals its number of physical triangles.

No proper-baseline assumption was needed. Nonnegative repair weights or arbitrary two unary prices per spoke, and protected or prescribed spoke bits, are all allowed. The only fixed part is the choice of frozen colors on each shore.

## Transversal theorem

Let tau be the ordinary odd-cycle transversal number of J (minimum vertices whose deletion makes it bipartite). Given such a set S of size tau, the exact minimum repair cost can be found using at most 2^tau directed minimum cuts on graphs of linear size in the remaining board.

For each assignment to S, reject clauses internal to S that fail, and reduce every cross-boundary clause to either no condition or a unary pin. The rest of J is bipartite; complement the variables on one shore of each component. Every surviving forbidden word (b,b) becomes a forbidden mixed word, exactly one directed implication. Insert its infinite-capacity directed cut arc, and insert terminal arcs for the two unary costs and pins. With capacity infinity chosen above the sum of finite costs, one cut gives the exact optimal remaining assignment or detects infeasibility. Reverse the gauge and restore the branch bits. This solves the physical problem, not a quotient relaxation.

Conversely, for the local edge-by-edge representation by implication cuts, a gauge on the unbranched variables must complement exactly one endpoint of each surviving edge: both same-word forbiddances require opposite gauges. Thus S hits every odd cycle precisely when the remaining binary clauses can *all individually* be made implication-cut clauses. This describes the exact branch parameter for this representation, not a lower bound for all possible optimization algorithms. Forced-unit or other reductions could further lower it.

A useful geometric upper bound is obtained by removing every spoke incident with an odd-cycle transversal of G[C] or G[W]: the remainder lies in the product of two bipartite graphs. The actual induced spoke graph can have a substantially smaller transversal.

## Why this improves signed frustration

When changing to flip variables relative to an old legal spoke word a, the sign of the two-spoke constraint is 1 XOR a_x XOR a_y, if sign 1 means the gauge needs to be opposite. This is because the edge in actual colors always forbids a same-bit word. In particular switching by the named old spoke bits makes all constraints negative, independent of frozen-edge color and of whether the rail was flipped. The signed frustration of the unrestricted spoke graph is therefore simply

    f = min over vertex bipartitions of (# edges whose endpoints are on the same shore).

Equivalently f is the edge odd-cycle transversal number. Gauge methods which insist on retaining whole link components can only have a larger defect count. By taking one endpoint of each same-shore edge we get tau <= f. Conversely for a fixed deletion S, color the bipartite complement and reinsert S one vertex at a time, choosing its shore to make at most floor(d_preceding/2) incident edges monochromatic. Hence

    tau <= f <= sum_{s in S} floor(deg_J(s)/2) <= floor(B/2)*tau

if the book cap (triangle incidence per spoke) is B. For page cap 4 the possible factor-two saving in the exponent is sharp. Branching on spokes can split old link components and discharge multiple page defects at once, instead of paying one branch for each defect edge.

## Sharp physical example at degree nine and page cap four

Take G[C] to be two 5-cycles sharing exactly one vertex v, with no other edges (nine centers); W={w}, and join w to all centers. This is a K4-free graph, with degree of w exactly nine, degree of v five, and all other vertices degree three. The maximum book is four (edge vw). In the old legal coloring all spokes are zero and all ten center edges are one; freeze all center edges at their new color zero. The old proper-exterior assumption is vacuous. Now J is the bouquet of two pentagons. Since they are edge-disjoint, every bipartition loses at least two edges and deleting one edge from each suffices, so f=2. But deleting the shared spoke vw leaves two paths and tau=1.

The exact unit-cost minimum for the new spoke colors is five flips, obtained by setting vw to one and taking a minimum two-vertex cover of each remaining four-vertex path. There are three such covers of each path, producing nine optimal repair words. If vw is zero, both endpoint spokes of each path must be one and one of its two middle spokes must be one, costing six. Thus the two-cut branch gives the exact result, while counting one independent branch per defect page budgets four cuts.

## Archive roots

- [Physical ternary palette board = Cartesian product of two K3,3s](https://github.com/eliottcassidy2000/math/commit/9c126c4044376076c3848c83b011e13fd17fbcd8) is the correct precedent for an actual named product rather than a coarse incidence count. Here the variables are product *sites*, not the quotient of independent gauges.
- [Dual odd-cycle transversal for cyclic faces](https://github.com/eliottcassidy2000/math/commit/a206b3abea19bdba23d8fde14d0326826e79b5f6) switches the orientation of a whole face; here removing a branching site makes *all* of its neighboring constraints unary, an exact compiler.
- [Moonshine wired frequency-two constrained cover](https://github.com/eliottcassidy2000/math/commit/2c41aeb23a44f3398a6abe386d0e4584887bef8c) supplies the shared-vertex saving rather than summing independent edge deficits.

Remaining challenge: permit changing the frozen rails/exterior while maintaining legal internal triangles. This theorem gives the exact price of any fixed choice, including choices with arbitrary previous nonproper spokes.
