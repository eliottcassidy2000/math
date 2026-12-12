# Refined metagraph line estimate: O(n^(-3/2)) relative gap

This improves [the previous O(1/n) result](hadamard_metagraph_line_walsh_height_lock_20261212.md). Sampling and normalization are unchanged: keep a forced Hamilton spine, reverse all chords to get the other endpoint, divide the count by μ=n!/2^(n−1). The statement is about mean absolute gap, not every individual line.

All Walsh terms of degree ≥6 have ordinary-tournament L² norm O(n^(-3/2)) by the exact spectral sum. The same is true of the single length-four path terms: k=4,c=1. These components are invariant under relabeling when considered as full sums. By the size-bias identity and Cauchy–Schwarz from the prior note, they have tiling-law L¹ norm O(n^(-3/2)).

The outstanding term is the degree-four sum over two vertex-disjoint wedges (length-two paths). Write W for the signed sum of all wedges. The signed sum over unordered disjoint pairs of wedges is

    (W²−number_of_wedges)/2 − O,

where O is the signed sum over unordered distinct wedge pairs with at least one common vertex. Each disjoint pair has coefficient magnitude 4/(n)_4 with its wedge-product sign.

The ordinary-tournament L² norm of O is O(n^(5/2)). For pairs not sharing an edge, each support uses at most five vertices and four edges, and has bounded multiplicity (only finitely many ways to partition its four edges). There are O(n^5) such supports. If the wedges share one edge, that sign squares to one; only two leftover edges remain. When those two meet there are O(n³) supports and O(n) possible shared edges per support. When they are disjoint there are O(n⁴) supports and only O(1) possible shared edges per support. Distinct Walsh supports are orthogonal. Thus O/(n)_4 also costs O(n^(-3/2)) in tiling L¹ by size-bias.

Finally, write W+ and W− for the endpoints. The exact quadratic score formula makes W+−W− an endpoint chord-score difference, of L² norm O(√n) under the tiling law. Each W has tiling L² norm O(n^(3/2)): its chord–chord monomials have bounded coefficients and O(n³) distinct supports; its spine–chord part is just the endpoint linear combination; its deterministic spine–spine contribution contains at most n−2 wedges. Consequently E_tiling|W+²−W−²|=O(n²), which is only O(n^(-2)) after the degree-four normalization. The original quadratic difference itself has mean absolute size O(n^(-3/2)). Combining all terms proves the improvement.

**What it says about relative scale.** A typical arbitrary tournament height fluctuates on the n^(-1/2) relative scale, while the mean absolute difference between joined presentations is at most n^(-3/2). The apparent leading degree-four obstruction cancels because, away from overlapping wedges, it is just the square of the already shared degree-two read. No lower bound for this line-gap scale is claimed here.
