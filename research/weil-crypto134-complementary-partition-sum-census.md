# Complementary partition-sum banks: exact integral coverage and census (directory 134)

[Source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000134-owf-can-help-key-agreement/README.md), first introductory paragraphs only, motivates the abstract logical pattern of two individually insufficient objects becoming sufficient jointly. This is a standalone linear-algebra/combinatorics investigation unrelated to constructing key agreement.

## Two incomplete shores

Fix a labelled n-set E and a partition P into r nonempty blocks of sizes d_1,...,d_r. Another partition Q has s nonempty blocks. For a vector x in R^E keep only its P-block sums and Q-block sums. Form the bipartite multigraph G(P,Q) with left P-blocks, right Q-blocks, and one named edge e for each original element. Parallel edges are allowed and count as cycles of length two. Negating the Q rows turns the combined matrix into an oriented incidence matrix.

**Theorem 1.** Over every field the rank is r+s−c, where c is the number of graph components; the kernel dimension is n−r−s+c. Every nonzero Smith factor over the integers is one. The two shores together determine every coordinate iff G is a forest. This is compatible with each shore separately failing (each has a non-singleton block).

Proof: choose a spanning forest, remove one vertex row from every component, and order leaf elimination. The resulting square minor on forest edges is integral unimodular; each component contributes one row dependence. Extra edges close independent fundamental cycles, giving a kernel basis over integers as well. In the forest, each edge coordinate equals a signed sum of budgets on either side of the cut induced by deleting that edge. The condition r+s≥n+1 for a connected tree is exact, not merely dimension counting.

**Erasure extension.** If G is a forest and k_C vertex sums are missing in component C, the lost dimension is exactly Σ_C max(0,k_C−1). Remaining rows are independent unless the component is entirely retained. Thus exactly one missing budget per component is free, and any further missing budgets create an independent ambiguity. Any two deleted vertices in a tree witness a unit ambiguity by alternating signs along their unique joining path. Over Z this is a saturated description.

## Exact enumeration with one fixed partition

Assume s=n−r+1 so a joint forest must be connected. The number of possible *unlabelled* Q partitions yielding invertibility is

                         s^(r−2) ∏_i d_i.                      (1)

The formula also covers r=1 and s=1 (the respective outputs must be singleton and one-block partitions). To prove it, temporarily label all s capacity blocks. For r,s≥1 the enumerator of labelled bipartite spanning trees on K_{r,s} is

 Σ_T ∏_i x_i^(deg_T(i)−1) ∏_j y_j^(deg_T(j)−1)
       =(Σ_i x_i)^(s−1)(Σ_j y_j)^(r−1).

This standard multivariate tree identity follows from the weighted Matrix-Tree theorem on K_{r,s}, taking edge weight x_i y_j and factoring out ∏x_i∏y_j. For clarity, delete one right vertex row in the Laplacian. Its left diagonal block is diag(x_i Y), Y=Σ y_j. The Schur complement on the s−1 retained right vertices is X diag(y_j)−(X/Y) yy^T, X=Σ x_i. The determinant lemma makes its factor 1−Σ_{j<s} y_j/Y=y_s/Y. Multiplying determinants yields precisely X^(s−1)Y^(r−1)∏x_i∏y_j. Set all y_j=1 and extract left degrees d_i. This counts (s−1)!s^(r−1)/∏(d_i−1)! trees. Assign the d_i original named elements to the incident edges in d_i! ways each. Divide by s! to forget right labels, a free action. Equation (1) follows.

For arbitrary s, let c=r+s−n. If c<1 or c>r there are no complementary partitions. Otherwise partition the *left block labels* into c nonempty groups I; write r_I=|I|, n_I=Σ_{i∈I}d_i, s_I=n_I−r_I+1. Then the count is exactly

 (∏_i d_i) Σ_{partitions of [r] into c groups} ∏_I s_I^(r_I−2).  (2)

Indeed each component contains whole left blocks, must be a tree, and has exactly s_I right blocks. Apply (1) independently in each group, with no further division since the labelled left components identify the groups. This is an exact enumeration depending on block sizes, not on their names or layouts.

Example: for d=(2,2,2,2), n=8 and r=4, there are respectively 400,176,24,1 complementary partitions with s=5,6,7,8. At s=5 the tree count 5²·2⁴=400 already exhibits the 5/4/16 echo as an actual product, not a forced number analogy.

Independent exhaustive check: for n=1,...,8, all 66 integer partition types of n were represented by a fixed labelled partition P. Every Q set partition was generated as a restricted-growth string and tested by union-find on the joint multigraph, rejecting a repeated component connection. The 106,927 individual trials agree with (2) in every s-bin. No floating point is needed for the enumerator (single left group contributes d_i/s_I=1); the code used harmless rounding only on tiny exact integer products.

## Three archive mechanisms plus peer extension

- [Cyclic fault signature junction tree](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/ramanujan_cyclic_fault_signature_junction_tree.md) has one edge per boundary between a component and its preceding signature. When these are treated as the two partitions of the named boundaries, that tree is *exactly* the condition in Theorem 1, with one removable budget. Equation (1) counts all such abstract trees for fixed first-shore sizes, not necessarily their cyclic geometric realizations.
- [Arbitrary-arity Hall incidence-forest decoder](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/erdos600_hall_incidence_forest_unbounded_row_arity_20261214.md) uses scalar boundary costs but allows arbitrarily high row degree. This is a unit-coefficient, dual incidence special case where all reconstruction is explicitly integral and every extra row erasure has a fixed rank price; it does not extend the general Hall-decoding theorem.
- [Two-level covariance locality](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/tree-covariance-d-ary-two-level-locality.md) uses the very same labelled overlap multigraph of two partitions. Equal block sizes d on both shores make it d-regular, so d≥2 forces cycles and joint block-sum noninjectivity. Named LCA pair queries retain a different register and can avoid this loss.
- Peer [balanced edge-product component law](https://github.com/eliottcassidy2000/math/commit/8cfd70849221f4c6bcd191f6d4be752a6dd8ec78): component count c gives 2^c lifts of consistent vertex-sign products along edges. Our dual block-sum system has one dependency for each c and n−r−s+c cycle degrees. This is literally the two ends of the incidence map, not an analogy between unrelated c-dependent counts.

No conclusion about the source's primitive or any open number-theoretic conjecture follows.
