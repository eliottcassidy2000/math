# Exact cross-component witness compression by tensoring Hall slopes

Start from [the witness-pair model](https://github.com/eliottcassidy2000/math/blob/804356a06578685a15e34c4944c5b4498f80e9c2/research/erdos600_exterior_witness_compression_exact_matching_20261214.md). Let the missing-edge graph Z across two shores have connected components Z_i on A_i × D_i (isolated vertices allowed). A named page is a non-hole, with one exterior witness. **No restriction on six-cycles in Z is needed for the cross-component formula below.**

A page of type (i,j), i≠j, can share a witness only with one page of type (j,i). The two crossed holes force exchanged component indices, and a third tied page would have to have both types at once. A page of type (i,i) can share only with other pages within i. Thus each unordered pair {i,j} can be optimized independently, by the matching number of the bipartite product of Z_i, oriented A_i to D_i, and Z_j, oriented D_j to A_j. Components with an isolated endpoint have no saving. Within each component the residual optimization is the minimum partition of its named pages into induced matchings, reducing to ordinary matching under the original six-cycle condition. Each group is realized by one independent exterior witness.

## The product needs only two one-dimensional Hall profiles

For a bipartite graph U→V with no isolated vertices, find an inclusion-maximal nonempty X⊆U minimizing |N(X)|/|X|. Record (X,Y=N(X)), remove X,Y, and continue. Write (a_s,b_s) for the paired block sizes, with slopes r_s=b_s/a_s. The slopes are increasing: for a candidate X' at the next stage, the ratio of X∪X' in the original graph is the size-weighted average of the removed slope and the residual ratio. Strictness follows by maximality in case of equality. Every edge goes from a source block to its own or an earlier target block. Each diagonal block admits a coupling with uniform marginals, since every subset S⊆X has |N(S)|≥r_s|S|. For example, duplicate every source vertex b_s times and every target vertex a_s times and apply Hall. Diagonal blocks partition both shores: after removing X,Y, a residual target retains an original neighbor, and the increase of the minimum slope prevents an isolated residual source.

For a second oriented bipartite graph with block sizes (c_t,d_t), the product matching number is exactly
```
sum_(s,t) min(a_s c_t, b_s d_t).
```
The product of the two diagonal couplings has uniform marginals and implies a matching saturating the smaller shore of each product block, so the sum is attainable. For the opposite direction choose, in every block, the smaller side as a vertex cover of the full product. The ratio of target to source sizes is r_s d_t/c_t, monotone in both coordinates. If the source of an edge is not chosen, this ratio is less than one there; the edge runs into a coordinatewise earlier block, where the ratio is still less than one and its target is chosen. Hence even off-diagonal compatibility cannot increase capacity.

In particular biregular components give one slope per orientation and save min(|A_i||D_j|, |A_j||D_i|). For two balanced components, take Z_i with four sources and four targets, three sources adjacent only to the first target and the fourth adjacent to all four targets. Let Z_j be one hole. The two cross page classes each have size four, but their optimum saving is two, not four: the Hall blocks are (3,1),(1,3). Hence equal shore counts alone cannot predict the witness saving even for tree-shaped hole components.

The paper's main combinatorial invariant is the ordered list of mass pairs on the Hall blocks; it suffices for every cross-component product. It does not determine the within-component problem and does not settle the open Erdős #600 separation.
