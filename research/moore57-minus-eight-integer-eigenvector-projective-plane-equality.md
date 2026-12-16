# The shortest integer −8 mode would expose a projective plane of order seven

Conditional on a degree-57 Moore graph, extend the [radius-two integer test at eigenvalue 7](https://github.com/eliottcassidy2000/math/blob/1110e77cb8dfbe5177868c5eb2ac114fe8025550/research/fermat-moore57-cut-energy-gap-and-single-star-defect.md) to the other nonconstant eigenvalue. Every nonzero integral vector \(w\) with \(Aw=-8w\) has **squared norm at least 114**. Equality is equivalent to an induced incidence graph of a projective plane of order seven. Such an equality would additionally expose a Steiner \(2\!-\!(343,7,1)\) design outside the plane, with two resolutions labelled by the plane's points and lines. None of these conditional structures asserts the graph exists.

## Sharp equality structure at the local bound

At a root of value \(m>0\) (reverse sign if needed), the 57 first-layer values \(h_i\) sum to \(-8m\). The other neighbors of those first-layer vertices lie on disjoint second-layer branches. The sum down the \(i\)th branch is \(-8h_i-m\); since the entries are integral their square sum is at least the absolute value of that sum. Consequently
\[
\|w\|^2\ge m^2+\sum_i(h_i^2+|-8h_i-m|).
\]
The function of the integer \(h_i\) is strictly discretely convex, so at fixed sum it is minimized by two adjacent integers \(a=\lfloor-8m/57\rfloor\) and \(a+1\). Setting \(r=-8m-57a\), the exact bounds \(m^2+(57-r)f(a)+rf(a+1)\) for \(m=1,\ldots,10\) are
\[
114,\ 198,\ 252,\ 276,\ 270,\ 234,\ 168,\ 198,\ 330,\ 432.
\]
A coordinate with magnitude ≥11 already costs ≥121. Equality therefore forces \(w\) to have entries \(0,\pm1\). At every positive vertex the minimizing first layer has eight negative entries and 49 zeros; at every negative vertex the colors reverse. The sign counts agree since \(w\perp\mathbf1\). Its induced support \(S\) is thus bipartite, 8-regular, with 57 vertices in each part and no four-cycles. Each point reaches \(8\cdot7=56\) distinct other points in two steps, hence every pair has exactly one common line, and dually every line pair meets in exactly one point. This is a projective plane of order seven.

Conversely, given an induced such plane \(S\), an outside vertex meets at most one point and at most one line of \(S\), since a pair of same-side neighbors already has its common neighbor inside. For each nonincident point–line pair its unique common neighbor lies outside. These \(57(57-8)=2793\) pairs yield distinct vertices and exhaust all external incidences on both sides (each plane vertex has 49 external edges). Thus the signed indicator of the two sides is a \(-8\) eigenvector.

## The outside design is forced

Let T be the 2,793 outside vertices with two plane contacts, each labelled by its nonincident pair, and U the remaining \(3250-114-2793=343\) vertices. Writing \(s,t\) for the indicators of S,T, we have \(As=8s+2t\). The Moore identity \(A^2=56I-A+J\) gives \(At=57\mathbf 1-8s-9t\). In particular all 57 neighbors of each U vertex lie in T; every T vertex has 7 U neighbors. U is independent, and each pair in U has a unique common neighbor, necessarily in T. Therefore the sets \(N(v)\cap U\) for \(v\in T\) are exactly the blocks of a Steiner \(2\!-\!(343,7,1)\) design.

Fix a plane point p. Its 49 blocks (the labels whose point is p) partition U: every U vertex has distance two to p and hence a unique common neighbor with p. The same holds for each plane line, yielding two resolutions of this design. A point class and a line class share one block for a nonincident pair and none for an incident pair. Within T, between two different fixed point classes the induced edges are a matching of size 42. Indeed a vertex labelled \((p,\ell)\) has a common neighbor with a different point \(p'\) already on the plane exactly when \(p'\) lies on \(\ell\); otherwise its unique common neighbor is a T vertex in class \(p'\). For fixed \(p,p'\) exactly \(57-(8+8-1)=42\) lines avoid both, giving the matching. The dual line-class statement follows identically.

A useful consequence for the [maximum-cut colorings](https://github.com/eliottcassidy2000/math/blob/d26e0e4fbad2e05b6a97ba48f641859f459fb1b0/research/moore57-perfect-coloring-pentagon-ledger-and-spectral-pairing.md): orient their sign vectors to satisfy \((A+8I)z=\mathbf1\). Any two distinct such colorings disagree at **at least 114 vertices**, since their half difference is an integral \(-8\) eigenvector. Equality would force exactly the plane and the labelled outside design above. This does not show that this distance, the coloring, or the Moore graph is attained.
