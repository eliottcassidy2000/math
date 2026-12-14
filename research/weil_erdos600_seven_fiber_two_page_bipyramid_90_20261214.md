# A 90-edge seven-fiber mask from three glued bipyramids

For every fiber size \(t\ge7\), there is a tripartite mask with
\[
18(t-2)\ \text{edges, each lying in exactly two triangles}.
\]
At \(t=7\) this gives **90 edges on 21 vertices**, with sixty triangles. It extends the [six-fiber benchmark](https://github.com/eliottcassidy2000/math/blob/6f8438c149ce817142ed23da0dcd4cbdd1414e88/research/erdos600_six_fiber_two_page_unique_72_mask_20261214.md) by a different construction. The new minimum fiber size seven is sharp *for this connected-rim construction*; we do not claim an unrestricted local upper bound at seven.

On any unique-page base, masks may be substituted independently for each old triangle, as in the [single-page lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md). Hence \(F_2(tn)\ge6(t-2)F_1(n)\) for \(t\ge7\), and \(t=7\) gives an explicit 4050-edge graph of order 189 on the 27-line carrier. This is not a comparison against unrestricted extremizers at that order.

## Build the three rims before adding their poles

Let \(r=t-2\). The three finite rim classes \(A,B,C\) each have \(r\) sites indexed by \(\mathbf Z/r\). For links between \(A,B\) and between \(B,C\), retain shifts 0 and 1: the latter index minus the former is 0 or 1. From \(A\) to \(C\), retain instead shifts 3 and 4. Each pair graph is a single cycle of length \(2r\), because its two matchings differ by a generator. No triangle uses only rim sites, because the first two shifts sum to an element of \(\{0,1,2\}\), disjoint from \(\{3,4\}\) for \(r\ge5\).

Add two poles in each fiber, both joined to every rim site in the other two fibers. Put no edges between poles and no edges within a fiber. Now every triangle is one pole and one adjacent rim pair in the opposite two classes. Each rim edge has exactly the two opposite poles as pages; each pole–rim edge has exactly the two neighbors of that rim site in the third class as pages. There are \(6r\) rim edges and \(12r\) pole–rim edges.

Topologically, the triangle complex consists of three suspensions of \(C_{2r}\), glued at rim vertices only. The dual graph whose vertices are triangles and edges are shared sides has three components. A pole has a single cycle of length \(2r\) as its link. Each rim site has two disjoint 4-cycles as its link, one in each incident bipyramid. Splitting every rim site by its two link components gives three disjoint triangulated spheres, each with \(2r+2\) vertices, \(6r\) edges, and \(4r\) faces. Before splitting, the characteristic is \(3(r+2)-18r+12r=6-3r\); at \(r=5\) it is \(-9\), even though no individual component is a positive-genus surface. The shared vertex labels, not extra triangles, account for the difference. This is a finite topology dictionary, not a claim about a wild embedding.

## Why there is no smaller connected-rim realization

Suppose every pair of rim classes is a single two-regular cycle. For \(r\le3\), two size-two neighborhoods in the third rim necessarily intersect, producing a rim triangle on each rim edge (where the required two-regular graph exists). For \(r=4\), triangle avoidance on an \(A,B\) edge forces the two neighborhoods in \(C\) to be complementary. Following the connected alternating \(A,B\) cycle makes every \(A\)-site have the same two neighbors in \(C\), contradicting two-regularity of the \(A,C\) graph. Thus \(r\ge5\) is necessary. Dropping connectedness is a genuinely different case: at \(r=4\) the six-fiber optimum can be realized with disconnected opposite rims, consistent with its split labels.

The same check separates cross-page safety from maximal edge count: once the three pair cycles are fixed, the only possible unwanted triangles are the rim-only triples, so a two-shift sum test certifies the whole gluing without counting graph-wide pages one at a time.
