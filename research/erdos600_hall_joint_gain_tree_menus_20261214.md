# Joint gain-tree menus for the sparse Hall decoder

The [marked gain-defect decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) gives every marked parent the same global alphabet of size at most \(1+2\cdot3^k\), where \(k\) is the number of marked exit rows deleted to balance the positive magnitude ratios. Its running time consequently has a \(3^{kt}\) factor when \(t\) parents are supplied whose deletion makes the shared-exit graph bipartite.

**Joint menu theorem.** In the same model there is a family of ordered symmetric alphabets, including zero, each of size at most \(2k+3\). At least one alphabet contains a rescaling of an exact optimum. One may enumerate at most
\[
  N_k=1+\sum_{s=1}^k\binom{k}{s}\,2^s(s+1)^{s-2}
\]
such alphabets, with polynomial work per entry. Thus one obtains time
\[
  N_k(2k+3)^t\,\operatorname{poly}(n,m,k,\text{input bits})
   =2^{O(k\log(k+1)+t\log(k+2))}\operatorname{poly}(n,m,\text{input bits}).
\]
Use the smaller bound of this and the individual-label decoder. This improves the product of the two parameter dependencies, not every choice of parameters.

### The witness supplies one common tree

Work in the same positive gauge as the marked gain-defect decoder, keeping the source norm \(\sum_v\mu_v |y_v|\). A good exit has equal coefficients in the gauged coordinates. For each marked row fix an orientation and record the positive ratio \(r_e\) by which its head magnitude is multiplied relative to its tail magnitude if that row is active (its output is zero). Orientations are row-specific, including on parallel rows.

The [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) gives an optimizer whose nonzero support has a spanning tree of active two-parent rows; it applies with the weighted source norm since it uses only the one linear normalization within each sign chamber. On good edges in that tree, magnitudes agree. Contract all good edges of **that active tree**, not the good components of the full graph. The quotient is a tree on \(s+1\) vertices with exactly the \(s\) distinct marked rows that the active tree used. In particular all parents share one rooted propagation of gains: they do not choose independently which long products appear.

Enumerate a subset of \(s\) marked rows and each abstract tree on \(s+1\) vertices with those distinct labels on its oriented edges. If \(s=0\), use \(\{0,\pm1\}\). Otherwise normalize at the tail of the smallest named edge and transport along the tree using \(r_e\) or \(1/r_e\). Include zero and both signs of the resulting \(s+1\) magnitudes in the alphabet. The quotient of the actual witness occurs in the list; root normalization is harmless by homogeneity. A menu whose abstract shape is unrealizable in the original exit graph cannot give a false improvement: the decoder still prices all original rows and returns only actual site assignments.

### Menu count and exact optimization

For an explicit enumeration, root at the tail of the smallest named edge, and identify each nonroot vertex by the edge to its parent, regardless of the direction marked on that edge. The resulting vertex set is \(\{0,1,\ldots,s\}\), and the tree contains the edge \(01\), pointing away from the root. Conversely every such vertex-labeled tree gives an abstract edge-labeled tree after setting the other \(s-1\) orientations. Prüfer codes give \((s+1)^{s-1}\) labeled trees; symmetry and the fact that each tree uses \(s\) out of \(\binom{s+1}{2}\) possible edges show that a fraction \(2/(s+1)\) contains \(01\). The claimed count follows, including \(s=1\). Generating all Prüfer words and retaining that edge costs only a factor \(O(s+1)\) per retained topology before assigning orientations.

For any menu, fix its labels on the \(t\) odd-cycle transversal vertices, switch the remaining bipartition, and apply the [ordered-label Monge cut](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md). An unequal row between two free sites is still a Monge absolute difference of positive multiples. Leakage minus a trial multiple of the weighted norm adds only unary terms. Use the strict negative predicate and exact rational bisection as in that note. A uniform polynomial bit bound follows from at most \(k\) gain factors in a label, forest products of input coefficient ratios for the gauge, and polynomially many rows and sites in a candidate ratio. No prime factorization or prime-inventory bound is needed.

When \(t=0\), no menu is needed at all: switch the global bipartition and take coordinatewise absolute value, which cannot increase an absolute difference and preserves the source norm. Normalize the resulting nonnegative vector by a linear mass constraint, and linearize each absolute difference with a slack variable. Rational linear programming then handles arbitrary gains directly.

### Replay and scope

An independent finite count enumerated partitions of the \(2s\) oriented row-end symbols into \(s+1\) classes and rejected loops and cycles in the quotient. The counts for \(s=1,\ldots,6\) were \(1,4,32,400,6912,153664\), matching the formula. This checks the counting, not the optimization proof.

Atlas connection: [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost) asks which common data independent observers have lost. Here the missing datum is one contracted active tree. It reduces the joint search even though the union of all possible individual labels can still be large. This is an exact algorithm for compact rational two-parent exits, not a result for arbitrary row arity, not an Erdős #600 extremal claim, and not a construction of an absolute shtuka.
