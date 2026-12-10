# Moving Sidon repair and the Euclidean forest of bad rectangles

The [finite local repair bound and its sharp exponent](https://github.com/eliottcassidy2000/math/commit/1b0384c5ae6c5f3c347e90bfc6c71b207340dfab) allow fixed windows of length \(H\). For two-representation sets, the [exact reflection lift](https://github.com/eliottcassidy2000/math/commit/d454bb70a9f5bd274ee95da3ed2ecbbfd2c7ea47) gives a single globally nested repair with an explicit constant. It also reveals a binary arithmetic forest governing compatible extremal rectangle motifs.

## One repair at every scale

Let \(H(a)\) be any nondecreasing nonnegative integer function for positive integers \(a\). Every \(B_2[2]\) set \(A\) has a subset \(A'\) such that every \([a,a+H(a)]\) intersects \(A'\) in a Sidon set, and for every \(N\),
\[
  |(A\setminus A')\cap[1,N]|\le \lfloor H(N)^2/4\rfloor.
\]
To construct the repair, mark a bad motif if its span is at most \(H\) evaluated at its own leftmost point. Every repeated sum uses either a nondegenerate rectangle with unordered distinct sides \(d,e\) and span \(d+e\), or a three-term progression of step \(d\) and span \(2d\). The reflection lift gives at most one rectangle per side pair. The only possible two occurrences of a three-term progression of the same step are neighboring translates inside a four-term progression: the lift of its three symmetric points at a non-adjacent translate would contribute three representations. Thus at most one point per motif type suffices, even if both progressions are marked (delete a common point). Select deletion points inside a marked motif, so each deletion at or before \(N\) is charged to a type with span at most \(H(N)\). There are \(\sum_{1\le d<e,\ d+e\le H}1\) rectangle types and \(\lfloor H/2\rfloor\) progression types, in total \(\lfloor H^2/4\rfloor\). Monotonicity ensures any motif lying inside a required window is marked.

In particular if \(A\) had positive lower square-root density \(c=\liminf |A\cap[1,N]|/\sqrt N\), the single board \(A'\) obtained with \(H(a)=\lfloor\eta a^{1/4}\rfloor\) still has lower square-root density at least \(c-\eta^2/4\). This also works for any smaller moving window with \(o(\sqrt N)\) cumulative cost. This does not prove a globally Sidon subset of that density: repeated sums with widely separated endpoints remain unconstrained.

## Exact packing of pairwise compatible nondegenerate rectangles

A normalized rectangle \(0,d,e,d+e\), \(d<e\), has exactly two triple types up to translation **and reflection**, encoded by the unordered pair of consecutive gaps:
\[
   \{d,e\},\qquad \{d,e-d\}.
\]
Two different rectangle motifs can sit at far-separated macro-indices without their cross sums violating the bound of two if and only if their two type sets are disjoint. Indeed mixed representation multiplicity is the size of the intersection of one rectangle with a reflected translate of the other; multiplicity at least three is precisely a shared triple type. A shared type gives a violating cross sum regardless of how far the two macros are spaced.

Place the pair \(\{x,y\}\) with \(1\le x\le y,\ x+y\le H\) at a vertex. Each unequal pair has one parent \(\operatorname{sort}(x,y-x)\); its parent edge is exactly a rectangle of span \(x+y\). Its children are \((x,x+y)\) and \((y,x+y)\) when they remain in the triangle (coinciding at equal pairs). This is a forest of Euclidean subtractions rooted at equal pairs, one component per gcd. Therefore the exact optimum for mutually compatible nondegenerate rectangle motifs is the matching number of this finite binary forest. A matching can be realized as disjoint bad windows in a \(B_2[2]\) set by placing the motifs on macro-indices with unique unordered pair sums, spaced enough to isolate different macro-pairs. Inside each block the rectangle is \(B_2[2]\), while the matching verifies each mixed pair, as above.

For a reproducible count, process pairs by decreasing sum, with a leaf marked free. A vertex stays free if none of its children is free; otherwise match it to one free child and mark the vertex not free. This is maximum by the elementary tree recursion: a free child can accept a parent edge without costing its own subtree optimum; a saturated child cannot improve that optimum by doing so. The matching counts at \(H=20,100,400,1600\) are \(42,1136,18307,293539\).

There is also an exact limiting constant for these rectangle packings. On the real triangle \(0<x\le y,\ x+y\le1\), run the same recursion with children taken only if their sum is at most one; write \(U(x,y)=1\) when the vertex remains free. Then
\[
   \lim_{H\to\infty} M(H)/H^2
   =\int_{0<x\le y,\ x+y\le1}(1-U(x,y))\,dx\,dy.
\]
For \(x\ge\delta>0\), each child step increases the sum by at least \(\delta\), so the recursion has fixed finite depth there. It is piecewise constant off finitely many lines on that subtriangle. The omitted strip has area \(O(\delta)\), and the grid count in that strip is \(O(\delta H^2+H)\). This proves the limit by Riemann sums and then \(\delta\downarrow0\). This constant describes the separated-rectangle construction, not the sharp constant of arbitrary repair instances.
