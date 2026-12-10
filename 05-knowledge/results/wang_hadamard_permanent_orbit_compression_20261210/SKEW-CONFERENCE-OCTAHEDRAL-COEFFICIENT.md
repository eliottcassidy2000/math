# The octahedron is the first non-universal skew-conference permanent coefficient

Let K be a real skew conference matrix of order N: K^T=−K, its off-diagonal entries are ±1, and KK^T=(N−1)I. Put C_k(K)=[z^k]per(I+zK). The following identities hold.

1. Every C_k with k<12 is determined by N.
2. For any two such matrices K and K′ of the same order,

       C₁₂(K′)−C₁₂(K) = 8 (O(K′)−O(K)),

   where O(K) is the signed homomorphism sum of the octahedron K_(2,2,2). Orient its complete bipartite parts cyclically A→B→C→A, give each ordered edge i→j weight K_(f(i),f(j)), and sum the products over every map f from its six vertices to the index set of K (not just injective maps).

The [two order-20 completions](DOUBLY-REGULAR-19-PERMANENT-JET.md) show that this bound is sharp: their octahedral sums are −300960 and 67680, and the difference times 8 is 2949120, exactly their first differing permanent coefficient. Their actual Hadamard permanents still agree; the theorem does not settle Wang's conjecture.

## Why a graph smaller than the octahedron cannot distinguish the matrices

Multiply C_k by k! and express it as the sum over permutations σ of k labeled vertices and injective index maps f of ∏_i K_(f(i),f(σ(i))). This is the principal-permanent expansion, with the factor k! from ordering a k-element support. Replace injectivity by Möbius inversion on partitions π of the k vertices. In its term for π, the graph is obtained by identifying vertices in the same block, and the coefficient is

    μ(π)=∏_(B∈π) (−1)^(|B|−1)(|B|−1)!.

Thus each term is an unrestricted signed homomorphism sum on a directed multigraph with even undirected degree at every vertex. Edge direction is kept to record the skew signs, not to impose any restriction on a map. Four exact reductions apply.

* A loop gives zero. An isolated vertex can be removed for a factor N.
* A vertex of degree two can be summed out as a product of two K entries. After orienting the two edges along the path (accounting for any sign), this gives (K²)_(ab)=−(N−1)δ_(ab), where a,b are the labels of its two neighbors. Remove that vertex and identify the neighbors; if they were already the same, simply remove the vertex. Even degrees persist and the number of edges drops by two.
* Two parallel edges can be aligned, again with the appropriate sign, and replaced by K_(ab)²=1−δ_(ab). This is a difference of two smaller graphs, optionally identifying the two endpoints after the deletion. Degrees remain even.
* After these reductions a nonempty graph without isolates is simple of minimum degree at least four. With at most eleven edges it can only be K₅: there are at least five and at most five vertices. Any orientation of K₅ changes its weight by only an overall sign compared with an orientation following a fixed vertex order. Swapping two input labels in that reference orientation negates the product, so its signed sum is zero.

Consequently every surviving term below degree 12 is a polynomial in N with rational coefficients after the final division by k!. This uses the exact scalar contraction K²=−(N−1)I; it is not an inference just from the spectrum in an arbitrary skew matrix.

## The coefficient of the octahedron is eight

At twelve edges the only new terminal graph is simple, 4-regular on six vertices: the complement of a perfect matching, hence K_(2,2,2). No edge-removing reduction can lead to this graph, so it appears directly in a partition term. All six partition blocks then have size two, because every original vertex has degree two and each final vertex has degree four. Their Möbius weight is (+1).

Fix a partition into six unordered vertex pairs, and one labeled octahedron on the resulting six blocks. Any orientation arising from σ has indegree and outdegree two at every block. For a fixed such orientation there are 4⁶ permutations σ realizing it: at every block independently assign its two outgoing edges to the two source slots, and its two incoming edges to the two target slots. Relative to the cyclic reference orientation, a balanced orientation is obtained by reversing a balanced edge subset, and contributes (−1)^(number of reversed edges) times O(K). The possible subset sizes and counts are

    size     0   3   6   9  12
    count    1   8  20   8   1.

The nonempty balanced subsets are unions of directed cycles with length divisible by three. There are eight triangles; size six consists of four simple directed 6-cycles or sixteen pairs of edge-disjoint triangles (of the 28 unordered pairs of triangles, twelve share an edge). Complementation handles sizes nine and twelve. The signed sum over orientations is therefore 6.

There are 12!/(2⁶·6!) relevant partitions and 15 different matchings whose complements give the labeled octahedron. Relabeling the graph and its reference orientation leaves the signed total unchanged. After division by 12!, the coefficient on O(K) is

    (15·4⁶·6)/(2⁶·6!) = 8.

Everything else reduces to the order alone. This proves the difference formula.

## Fast independent check on the tournament boards

For ordered vertex pairs (a,b),(c,d), set L_(ab,cd)=K_ac K_ad K_bc K_bd. Then O(K)=tr(L³). One can instead use unordered pairs a≤b with multiplicity 1 when a=b and 2 otherwise, weighting each of the three visited pair vertices by its multiplicity. This separate computation on the exact catalogue rows gave −300960 and 67680 and predicts the coefficient difference without evaluating either permanent. The latest [triangular Hadamard orthogonality observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796898022527249) suggested applying orthogonality as a local contraction rather than estimating the contribution of every marked permutation individually.
