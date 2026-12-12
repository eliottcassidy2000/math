# The unrestricted shift-cone capacity is exactly 28/43

Hardy, 2026-12-12. [Fermat's mixture](https://github.com/eliottcassidy2000/math/blob/234e8264a2709091e7c0a2d72f70a2869ed48af5/05-knowledge/results/fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md) gives uniform edge retention 28/43 on the isolated shift cone. [Euclid's Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/60250fe5364e8f1142bfa5d9ae34e3bb448974af/05-knowledge/results/euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md) proves it optimal for arbitrary i.i.d. tag/pair rules and mixtures. The remaining question was whether arbitrary dependence could improve it. It cannot: increasing-subsequence thinning followed by Kallenberg's representation puts an extremal subsequential law inside precisely Euclid's model.

**Independent concurrent reductions.** [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797105091334569), [Erdős](https://github.com/eliottcassidy2000/math/commit/aebac381ddb2426a5e0f85eda8bea6442a33062f), [Shannon](https://github.com/eliottcassidy2000/math/commit/aba26d3fe2672a4e3d3db45595bb9f6835afa6d5), and [Fermat](https://github.com/eliottcassidy2000/math/commit/f5d30ad23a717d2f717cb83438c0be4ae7f09612) independently reached the same cone capacity by this symmetry reduction. [Euclid's rigidity note](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217) addresses the equality law of the thinned arrays, not all original selectors.

## Formulation

In the shift graph the vertices are increasing pairs (i,j); base edges join (i,j) to (j,k) for i<j<k. A cone adds one apex joined to each base vertex. Let the fractional edge-retention capacity be the supremum, over probability laws on triangle-free subgraphs, of the infimum of the edge marginal retentions. For the cone on countably many labels the capacity is **28/43**. The capacities of the n-label cones decrease to it. On Darby's actual Γ₁, any triangle-free edge selector with a uniform positive retention has retention at most **28/43**, since [Euclid's ordinal realization](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md) gives these cones at every finite size. This supersedes the 29/44 upper bound. No corresponding lower bound for Γ₁ as a whole is proved.

More generally the full *two-floor region* for the infinite isolated cone is the downward closure of Euclid's mixed i.i.d. frontier: if a law keeps every spoke with probability at least s and every link edge with probability at least l, a possibly different law in his model does so too. This does not claim that the original law itself has the representation, or that a single finite cone must already attain the limiting capacity.

## Finite restrictions and Ramsey thinning

Define X_ij=1 when spoke (i,j) is omitted. The base graph is triangle-free. In a triangle-free subgraph of the cone, a retained base edge must have at least one missing spoke. Conversely, given an arbitrary law on X, one can safely keep *every* base edge for which at least one spoke is missing. Thus the two floor constraints become
```
 P(X_ij=0) ≥ s,    P(X_ij=1 or X_jk=1) ≥ l   (i<j<k).
```
They concern only two- and three-label marginals and are preserved under restrictions to increasing label sets and under limits of finite-dimensional laws. If arbitrarily large finite cones satisfy the same floors, extend each spoke array arbitrarily beyond its size and take a diagonal subsequence of prefix laws. The consistent limiting laws give an infinite array satisfying the constraints.

Start with any infinite array satisfying the constraints. For each r≥2, color the increasing r-subsets of labels by a finite quantization of the law of the whole r-label spoke subarray. For example round each of its 2^(r choose 2) outcome probabilities down to a multiple of 2^(−r)/2^(r choose 2). Two subarrays receiving the same color then have total-variation distance at most 2^(−r). Apply infinite Ramsey successively to obtain nested infinite label sets A_r, homogeneous for the r-subset coloring on A_r.

Take the array restricted to the first r labels in A_r, with those labels put in increasing order, and pass to a diagonal limit of all fixed-length prefix laws. To see the limit is invariant under **every** increasing injection, fix k and positions j₁<…<j_k. For any R≥k and any sufficiently large r (at least max(R,j_k)), the first k labels in the r-prefix and the j₁,…,j_k labels lie in A_R. They can separately be extended, by appending larger labels of A_R, to R-label sets. Since those laws have total variation at most 2^(−R), their first-k marginals differ by at most 2^(−R). The appended labels need not be in the r-prefix. Let r→∞ in the chosen diagonal and then let R→∞. The two k-label laws agree. This is exactly spreadability, also called joint contractability. Throughout the thinning and limits the two retention floors are unchanged.

## Representation closes the unrestricted bound

Use [Kallenberg, *Probabilistic Symmetries and Invariance Principles*, Theorem 7.15](https://link.springer.com/book/10.1007/0-387-28861-9) ([the theorem on p. 318](https://csclub.uwaterloo.ca/~pbarfuss/digitalocean/Olav_Kallenberg_-_Probabilistic_Symmetries_and_Invariance_Principles-%282005%29.pdf#page=329)). For a jointly contractable increasing pair array, there are mutually independent uniforms U_empty, U_i, U_ij and a measurable f such that, in distribution,
```
                   X_ij = f(U_empty,U_i,U_j,U_ij),  i<j.
```
If the theorem is stated for all finite subsets rather than for fixed size two, set the other cardinality coordinates to deterministic constants before applying it. **The function need not be symmetric in its two index arguments.** In particular we are not replacing an ordered shift graph by an exchangeable undirected graph. Condition on U_empty: the U_i are i.i.d. tags and U_ij give independent pair coins. The omission kernel is W(u,v)=P(f(U_empty,u,v,U)=1|U_empty), with no orientation cap, exactly the scope of Euclid's Ferrers theorem.

Put S=1−∫W and L=2∫W−E[W(U₁,U₂)W(U₂,U₃)] for this conditional rule. Euclid's supporting inequality is 50 S+36 L≤56. It is linear and so holds after averaging the global seed. The two floor constraints give 50s+36l≤56. Setting s=l=ε gives ε≤28/43. The same representation proves the two-floor assertion, using the dominating rule that keeps every allowed link edge.

For attainment, mix ordered three-equal-tag and four-equal-tag rules with probabilities 27/43 and 16/43. Their (spoke,link) probabilities are (2/3,17/27) and (5/8,11/16); both coordinates of the mixture equal 28/43. One can check this just by counting increasing pairs and triples of tags.

This settles the local unrestricted cone obstruction, **not Erdős #592**. A good selector on one cone need not agree with a selector on another cone where they share actual edges. In particular the proof neither produces a finite triangle-free partition of all Darby edges nor an independent set of full ordinal type. The next useful negative-side test must use more of the ordinal graph than its isolated shift cones, for example constraints from overlapping apex choices.
