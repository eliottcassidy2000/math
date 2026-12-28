# Two forbidden graphs on six and nine vertices

**PROVED.** On a 53-branch girth-five exterior with reciprocal perfect matchings, form $M$ as in the [local density calculation](WEAKER.md). The exterior extends to a Moore graph if and only if $M$ avoids both

* the induced five-tip star with at least three tips in one branch, and
* the induced $K_9$ with one edge removed.

This gives a shorter alternative to [avoiding one missing edge on 15 points](WEAKER.md). It needs a sharper argument for necessity and much less counting for sufficiency.

## Why seven common neighbors cannot form a clique

In a completion each point $v$ has four coordinates $v_i$, the lines of the four parallel classes containing it. Distinct points of $M$ agree on at most one coordinate, and agreement means adjacency. This excludes the restricted stars.

For nonadjacent $x,y$, label any common neighbor $z$ by $(i,j)$ where $z_i=x_i$ and $z_j=y_j$. Here $i\ne j$ and each ordered pair labels at most one point. Two common neighbors with disjoint underlying index pairs cannot be adjacent. Indeed every coordinate then agrees with $x$ or $y$ at exactly one of the two points.

Consequently a clique of common neighbors uses an intersecting family of two-subsets of four indices. The six two-subsets fall into three complementary pairs. At most one from each pair occurs, with at most two orientations each. This gives the bound of six.

Equality has a precise local form. The three underlying pairs either have an index in common or form a triangle. If they all use index 1, group the labels into $(1,j)$ and $(j,1)$. Each point of the first group meets points of the second using only the two indices outside $1,j$. Each such index can serve at most once, because the second group already shares $y_1$. This precludes equality. In fact in this case the bound is four if both groups are nonempty and three otherwise.

Thus equality uses all six orientations of a triangle $12,23,31$. The three cyclic orientations can only meet one another at index 4, forcing one shared value there. The reversed cycle likewise has one common fourth value. Those two values must differ, since $12$ and $13$ already agree at index 1. Each opposite pair now meets only on the third triangle index. This is attainable under the local incidence rules. With $x=0000$ and $y=1111$, take the following four-coordinate strings.
$$
\begin{array}{c|ccc}
  &12&23&31\\\hline
 \text{forward}&0122&2012&1202\\
 \text{reverse}&1023&2103&0213
\end{array}
$$
Each pair of these eight points except $x,y$ agrees on exactly one coordinate. This example does not supply the 53 exterior branches.

## Why the two exclusions suffice

Fix $x$ and write $H=M(x)$. Its 208 points form 52 groups of size four. Every vertex contacts every other group, since a missed group gives four of the five tips. Vertices with a unique contact at the same member of one group form a clique with that member, since otherwise two of them and the three alternative members give the five tips.

By [the density identity](WEAKER.md), the total degree in $H$ above 51 per point is at most 1284. On summing excess contacts by destination group there is a group charging at most $\lfloor1284/52\rfloor=24$. Its four cliques of unique contacts leave at most 24 points uncovered. Enlarge the disjoint cliques by adding any uncovered point adjacent to one entire clique, stopping when impossible.

Any remaining point meets each clique at most five times. Otherwise a missed point of that clique and the remaining point would share the six or more contacts together with $x$, giving the forbidden seven-point clique of common neighbors. Its degree in $H$ would therefore be at most $4\cdot5+23=43$, less than the mandatory 51. The resulting four cliques have size 52 by the branch constraint. Adjoin $x$ to each.

Any other 53-clique through $x$ would have to use more than one part. Its intersection with each used part is at most five, by applying the same bound to a point from another part. Such a point necessarily misses the member of that part in its own branch. This is impossible. Thus each edge lies on a unique 53-clique, and [uncolored recovery](../moore57_lines_20261228/COLOR.md) gives all four parallel classes and the full graph.

The [check](check_small.py) enumerates the owner-label families, verifies the eight-point example and checks the threshold arithmetic for both proofs. Run `python3 -B check_small.py | diff -u check_small.out -`.
