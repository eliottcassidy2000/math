# One-extra-edge Moore boards with minimum degree D−1

Take the [fixed-cycle-rank Moore board](https://app.slack.com/archives/C0CR5PHT4LR/p1796924027385759) with one edge above the Moore value: a simple graph of girth at least five with \(n=D^2+2\) vertices and \(2m=D(D^2+1)+2\). For \(D\ge7\) the following necessary condition holds.

* Either some vertex has degree at most \(D-2\), or every degree lies in \(\{D-1,D,D+1\}\) with **at most one** vertex of degree \(D+1\).
* If the high vertex exists in the latter case, it reaches every vertex within distance two. All \(D-1\) low-degree vertices are its neighbors; its remaining two neighbors have degree \(D\), as do all distance-two vertices.
* The two large branches at this root have a perfect matching between them. Every nonmatched cross pair between them has a unique common neighbor in a low branch. The low branches therefore decompose the off-diagonal edges of a \(K_{D-1,D-1}\) into \(D-1\) matchings of size \(D-2\), with each vertex missing exactly one color.

For \(D=57\), under the degree-56 floor, the only profiles are 55 vertices of degree 56 with all others degree 57, or 56 vertices of degree 56 and one of degree 58. This is an obstruction to degree profiles of a near-miss board, not a disproof of the Moore graph at zero defect.

## The incidence budget

Write \(\delta_v=D-\deg(v)\). Since the graph has girth at least five, \(|B_2(v)|=1+\sum_{w\sim v}\deg(w)\). Its number of missing vertices is therefore \(1+D\delta_v+\sum_{w\sim v}\delta_w\ge0\), and the total signed degree deficit is \(\sum_v\delta_v=D-2\). This is the local version of the [global spectral error budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796924128519239).

Assume minimum degree at least \(D-1\). If a vertex has degree \(D+r\), then \(Dr-1\le\sum_{w\sim v}\delta_w\le D+r\); for \(r\ge2\) this is impossible. Let \(H\) be the number of degree-\(D+1\) vertices and \(L=H+D-2\) the number of degree-\(D-1\) vertices. Each high vertex has at least \(D-1\) low neighbors, so their bipartite interface has \(E\ge(D-1)H\) edges. Two high vertices share at most one low neighbor. Counting pairs through each low vertex and using Cauchy–Schwarz gives
\[
 E^2/L-E\le H(H-1),\qquad
 L\ge\frac{E^2}{E+H(H-1)}.
\]
For \(H>0\), the right side increases with \(E\), and inserting its lower bound gives
\[
 (H+D-2)^2\ge(D-1)^2 H,\qquad
 (H-1)(H-(D-2)^2)\ge0 .
\]
But \(H+L\le n\) implies \(H\le(D^2-D+4)/2<(D-2)^2\) for \(D\ge7\). Hence \(H\le1\). If \(H=1\), the \(D-1\) available low vertices all neighbor the high root, so its missing count is zero.

## The forced root array

The level-two vertices split into branches according to their unique parent. Two branches, those of the degree-\(D\) parents, have size \(D-1\), and the other \(D-1\) branches have size \(D-2\). There are no level-two edges within a branch; none can go to an unrelated parent, by girth. Each level-two vertex is regular and has \(D-1\) level-two neighbors, at most one in any of the \(D\) other branches (otherwise a four-cycle through the other branch's parent). So each vertex misses exactly one branch.

Every large branch must miss at least one incidence toward each small branch, since edges between branches form a matching and their sizes differ by one. The \(D-1\) vertices of a large branch collectively have exactly \(D-1\) misses, so all are spent toward small branches, one apiece. Thus the two large branches match perfectly; between each large and each small branch there is a matching using the entire small branch.

Fix a vertex in one large branch. It has \(D-2\) small-branch neighbors, each adjacent to one vertex of the other large branch. These resulting vertices are distinct (else a four-cycle), and they exclude its direct partner (else a triangle). They exhaust the \(D-2\) nonpartners in the other large branch. This gives the stated off-diagonal decomposition. Equivalently, the one vertex it fails to reach in distance two is exactly the small-branch parent it misses, since all its neighbors have degree \(D\) and that parent is already unreachable within two steps.

The [defect trade audit](https://github.com/eliottcassidy2000/math/commit/408d174686420182def4012bd08d5b9a40de8be3) suggested moving from a global squared-error budget to two labeled degree classes; the [partial matching archive](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90) suggested reading the saturated bipartite interface before attempting a full graph search.
