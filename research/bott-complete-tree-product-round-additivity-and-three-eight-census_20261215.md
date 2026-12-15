# Exact round additivity for complete mixing tree products, and the 3+8 census

Build on the [complete-host tree syndrome model](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md) and the [six-read cutoff and path batch formula](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md). In the specified bad-syndrome branch, the remaining hidden state is a pair \((x,y)\) in a **full** product of vertex sets of two trees, and every subsequent answer is truthful. A tree-edge query cuts one coordinate; an old cross-edge reread tests equality to one pair. For **every** positive number \(R\) of remaining batches and **arbitrary trees**, cross-edge rereads cannot improve the minimum worst-case cost. The exact cost is \(D_R(T)+D_R(U)\), not just a bound for paths or highly symmetric sizes.

## Push the holes into the next batch, then eliminate them by induction

Suppose an \(R\)-batch algorithm of budget \(B\) first asks \(k\) cut queries and \(w\) singleton-pair queries. Keep only the cuts in batch one. On their joint answer, the candidate rectangle \(A\times B'\) is a product of connected components of the cut trees. In this rectangle at most \(h\le w\) points were singled out by omitted queries. The old all-negative singleton branch solves every other point in at most \(R-1\) batches and \(B-k-w\) reads.

For \(R\ge2\), prepend the \(h\) singleton queries to the **first existing batch of that child**; if it has none, use an otherwise empty batch. A positive answer identifies the point outright. All negative answers leave the old child algorithm with its first batch already answered. If the rectangle consists only of listed points, querying all but one already suffices. Thus the restored full rectangle has an \((R-1)\)-batch algorithm of cost at most \(B-k-w+h\le B-k\). Inductively the restored rectangle admits a cut-only algorithm for the same budget. This inductive construction removes all point queries at the parent without blowing up depth or replacing an individual point with a possibly nonexistent isolating cut.

For the base \(R=1\), \(i,j\) cuts leave \((i+1)(j+1)\) nonempty rectangles in a full \(a\)-by-\(b\) product, so singleton tests must cover all but one point of every rectangle. Cost ≥ \(i+j+ab-(i+1)(j+1)\ge a+b-2\), due to \(i\le a-1,\ j\le b-1\). All tree edges attain that cost. In a sparse cross mask the base-case rectangles need not be full, so this proof alone does not establish the additive conclusion there; compare the [sparse-host cut-complexity result](https://github.com/eliottcassidy2000/math/blob/2953edce21c7d07c6194dfbdc81e9a6104367329/research/bott-sparse-mixing-final-bank-cut-only-and-np-complete.md).

For a single tree and positive \(R\), the cost is
\[
 D_R(T)=\min_{F\subseteq E(T)}
 \left(|F|+\max_{C\in\operatorname{cc}(T-F)}D_{R-1}(C)\right),
\]
where \(D_0\) is zero on a singleton and infinite otherwise. After a cut-only batch, every pair of component answers is possible, so the maximum of the sum is the sum of the separate maxima. This proves additivity by induction, with either budget-maximizing component available independently. The one-tree recurrence on a path yields the [known factorization budget](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md#any-number-of-rounds-for-paths-when-only-omitted-edges-are-used): minimize \(\sum_i(s_i-1)\) subject to \(\prod_i s_i\) covering the path length. The new elimination proves it remains exact when cross-edge rereads are available, for unequal lengths too.

## Which eight-vertex trees meet the six-read budget?

On a 3-tree \(D_2=2\). On any 8-tree, achieving \(D_2=4\) requires a partition into components of sizes 4+4, 3+3+2, or 2+2+2+2 obtained by deleting respectively 1, 2, or 3 edges. Indeed \(D_2=\min_F (|F|+\max_C |C|-1)\). The three stated shapes are all possibilities at four, and no cut count attains lower than four. The third case is equivalent to a perfect matching. A recursively bisectable tree is sufficient but far from necessary. The star has \(D_2=7\), since a cut always removes just one leaf from the central component.

An exhaustive labeled-tree check by Prüfer codes gives **255,920 of 262,144** 8-trees with at least one of these partitions. For mask values \(0,\ldots,7\), with bits for the three shapes in the above order, exact counts are
\[
(6224,\ 17360,\ 85680,\ 45360,\ 6720,\ 20160,\ 20160,\ 60480).
\]
The sums for the first and last flags independently agree with \( \tfrac12\binom84 4^2(4^{4-2})^2=143360\) and \(105\cdot 4^{4-2}\cdot4^3=107520\), respectively. The first count uses the unique equal bisection edge, and the last contracts the unique perfect matching of a tree and chooses the endpoints of each connecting edge. For reproducibility: decode every sequence in \(\{0,\ldots,7\}^6\) by repeatedly joining the smallest remaining leaf to the next entry and finally joining the two leaves. Iterate the size-\(j\) subsets of the seven edges for \(j=1,2,3\). Set bit \(j-1\) iff some such deletion leaves maximum component size at most \(5-j\); accumulate the mask histogram. The same trees need not achieve the five-read fully adaptive optimum (the [recursive bisection census](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-dyadic-tree-census-at-the-exact-odd-cutoff) counts 80,640).

This classifies the two-batch repair branch, not the read complexity of acquiring the syndrome in the first place or the integer data of a Gilbreath array.
