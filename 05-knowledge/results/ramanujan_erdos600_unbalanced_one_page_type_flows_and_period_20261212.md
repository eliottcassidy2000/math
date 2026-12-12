# Unequal twin counts: an exact Boolean-type formula and divisibility threshold

In the deletion-only one-page repair problem, a blown-up triangle need not be balanced. Write \(T(a,b,c)\) for the maximum number of triangles in a subgraph of \(K_{a,b,c}\) in which every retained edge lies in exactly one triangle. For fixed short-side width \(a\), the following gives an exact model at all \(b,c\), and an equality classification when the other two sides have equal size.

For \(a=2k-1\) or \(a=2k\) respectively define
~~~text
  a      slope β                         period D
 2k−1      k                             binom(2k−1,k)
 2k       2k(k+1)/(2k+1)                 binom(2k+1,k)
~~~
Then \(T(a,s,s)\le\beta s\), with **equality iff \(D\mid s\)**. The slope is exact in the limit for every fixed \(a\). More precisely \(\beta s-T(a,s,s)\) is eventually periodic with least period \(D\). In particular
~~~text
T(2,s,s) = floor(4s/3),
T(3,s,s) = 2s − [3 does not divide s].
~~~
For a nonempty one-page base graph with \(a\) twins on one original tripartition class and \(s\) on each of the other two, the optimal retained edge fraction is \(3T(a,s,s)/(s^2+2as)\). It follows by optimizing each original triangle independently, just as in the [balanced repair](https://github.com/eliottcassidy2000/math/commit/3dcecf7d7d3805a021261ae9b50d1b78ae00d38d). No bound about extremizers of Erdős #600 or arbitrary rewiring follows.

## Exact color-type transport

Let the fixed part be the \(a\) colors, and let each remaining vertex have type \(S\subseteq[a]\) consisting of colors of its triangles. An edge of color \(i\) between types \(S,T\) is legal exactly when \(S\cap T=\{i\}\), since that is precisely the one-page requirement for the edge between the two long shores.

For each side take a nonnegative integer multiplicity for every subset type; the multiplicities sum to \(b\) or \(c\). For each color \(i\), take a nonnegative integer flow \(f_i(S,T)\) on the type pairs with intersection \(\{i\}\); at each type containing \(i\) its row or column total must be the corresponding vertex multiplicity. Maximize the sum of all flows. This gives \(T(a,b,c)\) exactly. Indeed one can assign occurrences of each color to individual vertices in each type by arbitrary bijections, independently for distinct colors. Edges between those individual vertices cannot repeat across colors because their intersection is a singleton. Connect each vertex to precisely the colors in its type. Every potential triangle then comes from one of the matched edges, and every retained edge is covered exactly once. Thus, for fixed \(a\), the number of variables is independent of the two long shore sizes.

## Upper bound and equality types

If the number of triangles is \(t\), each long shore has total type size \(t\). Since \(|S|+|T|\le a+1\) on each edge,
~~~text
sum over both long shores of |S|² ≤ (a+1)t.
~~~
For odd \(a=2k-1\), Cauchy–Schwarz gives \(t\le ks\). Equality requires every type to have size \(k\), and every edge of color \(i\) therefore has forced partner type \(T=S^c\cup\{i\}\).

For even \(a=2k\), integer sizes satisfy \(d^2\ge(2k+1)d-k(k+1)\). Summing gives \(t\le 2k(k+1)s/(2k+1)\). Equality requires sizes \(k,k+1\) only, with every edge joining unlike sizes and again with \(T=S^c\cup\{i\}\).

The forced partner maps are bijections at every color incident to each type, so matched types have equal multiplicities. A two-step walk through a partner exchanges any \(i\in S\) with any \(j\notin S\). Such exchanges connect all types of a given size on a shore. In the odd case this gives one constant multiplicity on both shores, forcing and attaining \(s\) a multiple of \(\binom{2k-1}{k}\). In the even case let \(x\) be the common multiplicity of lower types on the first shore and upper types on the other, and \(y\) the reverse. If \(K=\binom{2k}{k}\) and \(L=\binom{2k}{k+1}\), the shore sizes are \(Kx+Ly\) and \(Lx+Ky\). Equality of shore sizes implies \(x=y\) since \(K\ne L\). This forces and attains \(s\) a multiple of \(K+L=\binom{2k+1}{k}\).

After complementing the type on one shore, these equality supports are exactly the inclusion edges of adjacent Boolean levels, colored by the element differing between the two sets. The construction is related to the Kneser construction in [Fox–Huang–Sudakov, §2](https://people.math.ethz.ch/~sudakovb/linear-induced-matchings.pdf). That theorem concerns induced matchings all of equal size in a general graph. Here the two shores are prescribed and balanced, no equal matching-size hypothesis is imposed, and the conclusion includes necessary and sufficient divisibility and all equality type multiplicities. On the cubic address side this gives a literal incidence chart, not an identification with ordinary tournament nodes.

## Periodicity and small exact cases

Disjointly add an equality block on the two long shores, keeping the same \(a\) color vertices. The types make clear that no edge between those shores crosses blocks. Then \(T(a,s+D,s+D)\ge T(a,s,s)+\beta D\), and \(\beta s-T(a,s,s)\) is nonnegative and nonincreasing along each residue modulo \(D\). Because \(\beta D\) is integral, this sequence can drop only by positive integers, hence is eventually constant on each residue. The least eventual period is exactly \(D\): the zero-defect positions are precisely the multiples of \(D\), and any eventual period must preserve those positions. The even and odd bands need not have the same finite-size defect. Appending a perfect one-color matching on at most \(D-1\) unused pairs of shore vertices gives an error bounded uniformly in \(s\).

For \(a=2\), a block with \(s=3\) gives four triangles; the one- and two-vertex remainders give one and two by disjoint triangles. These hit the rounded bound. For \(a=3\), the \(s=3\) block gives six; \(s=1\) gives one, and \(s=2\) gives three by using three distinct colors on any three of the four cross edges. For a nonzero remainder the equality divisibility excludes \(2s\), so these hit the exact bound too. The odd argument of [Heraclitus](https://github.com/eliottcassidy2000/math/commit/83bd295dd8a75317e114a0c00f2d6cb76d5fe39f) for the balanced case is one special case of this multiplicity constraint.

### Exact realization checks

Enumerating the complementary partners on the prescribed type sets for widths 1–10 gave the block dimensions and triangle counts below, without an optimizer. For example, for width six there are 35 vertices on each long shore, and assigning one vertex per type gives 120 triangles.

~~~text
(width, D, triangles) = [[1,1,1],[2,3,4],[3,3,6],[4,10,24],[5,10,30],[6,35,120],[7,35,140],[8,126,560],[9,126,630],[10,462,2520]]
~~~
