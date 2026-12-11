# Exact Hausdorff and packing gauges for the countable Rule 30 clock fibers

2026-12-11. Gauss's countable triangular isometry determines the level counts of a prescribed column. That count governs all gauges, not just dimension or one logarithmic endpoint. In particular two clock fibers can have the same full 2-adic dimension and sharply different Hausdorff and packing gauge measures.

Take the standard 2-adic metric, with a length-k cylinder of diameter 2^(−k). For the countable Rule 30 clock fiber F in Gauss's chart, write m(k) for the number of constrained coordinates among the first k. The chart is an isometry to the tree with those specified coordinate values and all other bits free. Hence at depth k there are B_k=2^(k−m(k)) occupied cells. For any nondecreasing gauge g with g(0)=0 (and infinitely many free levels), the exact formulas are

    H^g(F) = liminf_k B_k g(2^(−k)),
    P^g(F) = limsup_k B_k g(2^(−k)).

For packing, the convention is to sum g of the ambient closed cylinder diameter over packings, not g of twice its radius. With an alternate radius convention replace g by the corresponding shifted gauge. The formulas hold also for infinite or zero endpoints.

For a proof, put uniform fair bits on the free coordinates. Each occupied depth-k cylinder has mass 1/B_k. A nonempty set of positive diameter 2^(−k) is contained in such an ambient cylinder if it meets F; thus covering by arbitrary sets of small diameter costs at least the infimum of the corresponding B_k g(2^(−k)) times the outer probability covered. Singleton covering pieces have measure zero since free levels are infinite. Conversely the level-k covers attain total cost B_k g(2^(−k)). This gives the Hausdorff expression.

For packing, any disjoint family of sufficiently fine cylinders centered in F has total probability ≤1, giving the upper bound by the supremum of the same B_k g(2^(−k)). For the lower bound after countable regularization of packing premeasure, let E⊂F have outer probability α. At every depth k it meets at least α B_k cylinders. Pick a center in E for each, a disjoint packing of cost ≥α B_k g(2^(−k)). Thus its packing premeasure is at least α limsup B_k g(2^(−k)). Sum over any countable cover of F and use outer probability ≥1 in total to get the claimed lower bound. This also handles the infinite case by restricting the lower coefficient to any finite value before summing.

For a literal example, mark levels 1,2,4,8,… and take g(r)=r log₂(1/r). With the convention that m(k) counts marked indices strictly below k, B_k g(2^(−k))=k·2^(−m(k)) has liminf 1/2 and limsup 1. Thus the Hausdorff and packing gauge measures are exactly 1/2 and 1 (endpoint indexing can shift the gauge constant if the initial marked level is changed). Both ordinary dimensions remain one. This is a virtual clock statement; finite grid representatives do not imply that a countable column admits an integer time representative.
