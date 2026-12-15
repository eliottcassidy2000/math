# Bounded feedback for the marked cross-syndrome tree product

The [bad mixing syndrome](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-last-parallel-batch-has-a-different-exact-price) leaves one unknown endpoint in each omitted tree. Assume the host is complete and the unique lie is already spent. A newly read tree edge asks on which side of its cut the corresponding endpoint lies. A reread of a cross edge tests only one endpoint pair. The following estimates allow both query types, even after previous answers leave a nonrectangular set. This is separate from the cost of reaching the syndrome.

**Exactly six in two batches for the 3-by-8 paths.** This is between the previously derived five adaptive reads and nine reads in one final parallel batch. **More generally, \(R\) batches on two paths each of length \(t^R\) vertices cost exactly \(2R(t-1)\)** for integer \(R\ge1,\ t\ge2\), even if rereads and arbitrary variation of later batch sizes are allowed.

## Signature width

Suppose a batch uses \(i\) cut queries in the first tree, \(j\) in the second, and \(w\) point rereads. The \(i\) distinct tree edges leave at most \(i+1\) cut signatures, one for each component of the tree cut along them. Hence among candidates not singled out by point queries there are at most \((i+1)(j+1)\) outcomes, with at most \(w\) further outcomes from the points. For a batch of \(k\) reads, the total is bounded by
\[
 W(k)=\left\lfloor (k+2)^2/4\right\rfloor .
\]
Indeed \(W(i+j)\) bounds the product and \(W(k+1)-W(k)\ge1\), so adding point queries cannot exceed the bound. This is not a general binary splitting model. The corresponding [Gilbreath interval budget](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md) counts interval changes and has linear signature width rather than a product of two cut partitions.

If all paths through an \(R\)-batch algorithm use at most \(B\) reads, its total leaves are bounded by \(\max_{\sum k_i\le B}\prod_{i=1}^R W(k_i)\). This follows by induction: the first batch fixes \(k_1\), and *each* child has the same upper allowance \(B-k_1\) and \(R-1\) rounds, even if the child strategies differ. Non-full depth is included by allowing empty batches. By arithmetic-geometric mean this leaf count is at most \((1+B/(2R))^{2R}\). On the two paths in the square family this must cover \(t^{2R}\) possible pairs, forcing \(B\ge2R(t-1)\). For equality, cut both candidate path intervals into \(t\) equal contiguous groups in each batch. Every class has the required size for the next equal subdivision and needs only actual tree edges.

## Why five reads cannot be batched twice at 3-by-8

For five reads total, the capacity product \(W(k)W(5-k)\) is less than 24 except for \(k=2,3\), where it equals 24. Hence both depth levels must always saturate. To realize four signatures in two reads requires one cut in each tree; to realize six in three requires two cuts in one and one in the other. In neither case can point rereads attain that many outcomes, directly from \((i+1)(j+1)+w\).

If the first batch uses two reads, it must leave four groups of exactly six. Splitting the three-vertex path into sizes 1 and 2 against the same column partition cannot make equal-size rectangles. If it uses three reads with only one row cut the same unequal row sizes are impossible. The remaining option splits the rows into singletons, with the only column cut dividing 8 into 4+4 to give six outcomes of size four. In any such outcome all candidates lie inside one row, so two final reads can separate at most three, including point rereads (at most one extra signature per query on a single path). This contradicts saturation.

For six reads, separate all rows and halve the eight columns in batch one, then select all three internal column cuts of the surviving four-vertex path interval in batch two. An independent finite partition check for budgets five and six agrees, allowing all 24 point rereads as well as all nine tree edges. These bounds concern **a specified bad-syndrome repair branch**; they are not a lower bound on some other way of obtaining and repairing the initial graph data.
