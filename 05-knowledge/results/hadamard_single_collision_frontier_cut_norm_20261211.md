# Any two single-collision slices lose to one affine edit, at every odd prime

The [affine-edit theorem](https://github.com/eliottcassidy2000/math/commit/9076be8b52c875d069cfec95173b378963ce13f1) does not cover arbitrary one-collision slices. This note proves a radius-independent near-sharp norm bound for every such slice on an odd prime alphabet, without enumerating maps. It reduces the full optimum in the class of single-collision defects to *one* defective slice. It does not say that the best unrestricted one-collision slice is affine.

Write p=2m+1, δ=2−2 cos(π/p), and call a slice single-collision if its image has exactly p−1 elements (one double fiber, one missing image). Its folded count matrix A has row sums p except for one deficit 1, at the increment between the two preimages u,v. It likewise has column sums p except for a deficit 1, at the increment between the double image and the missing image. Indeed if k_y is the fiber size, the count in column b is ∑_y k_y k_(y+b). Inserting k=1+1_double−1_missing gives p−1 for the folded difference between those two special images, and p otherwise.

## The pair graph has a graded cut floor

Make a weighted bipartite graph with m input rows and m output columns and edge multiplicities A. Add one ground vertex and one unit edge to each deficient vertex, making the degree of every nonground vertex exactly p. The graph is connected: for each x outside {u,v}, the pairs {u,x},{v,x} have the same output difference and thus connect the two corresponding input rows through a column. In units of v−u, taking x=u+j(v−u) for j=2,...,m connects every consecutive folded input distance. Every output column has positive degree and the grounds attach. Here p prime ensures v−u generates the alphabet group.

For a nonempty set of nonground vertices, with a input rows and b output columns, the cut has size at least p|a−b|, by subtracting the two internal degree sums. If a=b the cut has even size (subtract twice the internal edges from p(a+b)); connectedness forces size at least 2. Hence the cut has size at least p when its set has odd cardinality and at least 2 otherwise.

Let φ_1≥⋯≥φ_(2m)≥φ_(2m+1)=0 be any sorted nonnegative vector of values on the vertices, the last value being ground. Summing edge energies against all nested cuts gives

    Σ_edges (φ_i−φ_j)² ≥ Σ_(k=1)^(2m) c_k(φ_k−φ_(k+1))²,
    c_k=p for odd k, 2 for even k.

An edge spanning several cuts contributes the square of a sum of nonnegative gaps, at least the sum of their squares. This is the step that retains the order of the intermediate cuts; a single average Cheeger ratio would lose it.

## Comparing with the mixed-boundary path

Set a_i=φ_(2i−1), b_i=φ_(2i), a_(m+1)=0. The weighted path on the right has energy ∑[p(a_i−b_i)²+2(b_i−a_(i+1))²]. To prove this at least μ∑(a_i²+b_i²), minimize the difference over b_i as real variables independently. For 0≤μ<p+2 its minimum is bounded below by

    [2p ∑(a_i−a_(i+1))² − μ(2(p+2)−μ)∑ a_i²] / (p+2−μ).

This follows by completing the square and using ∑a_(i+1)²≤∑a_i². The first sum has lower bound δ∑a_i² for the ordinary path with free left and grounded right end. Reverse the site order and use the positive sine vector sin(jπ/p); the residues at the endpoints are Dirichlet and Neumann, respectively.

Take μ=p+2−sqrt((p+2)²−2pδ), so the bound is nonnegative. On the original pair graph with ground value 0 the energy is p||f||²−fᵀKf, where K has off-diagonal blocks A and Aᵀ. The top eigenvalue of this nonnegative symmetric K is ||A||₂ and has a nonnegative vector. Hence

    ||A||₂ ≤ p−μ,
    μ ≥ pδ/(p+2) > δ/2   (p>2).

The first inequality in the second line follows from μ=2pδ/(p+2+sqrt((p+2)²−2pδ)). Thus the estimate approaches the exact affine-edit loss to relative error O(1/p).

If all defective slices of a gate have a single collision, the other slices have Euclidean norm at most p. The presence of at least two defective slices incurs an unnormalized loss ≥2μ>δ, strictly worse than the explicit single affine edit. This works at every radius. For example on alphabet 11, multiple one-collision defects are excluded without any slice census; the unresolved comparison is the spectral radius of one arbitrary single-collision slice with its permutive companions, or gates with more singular slices.
