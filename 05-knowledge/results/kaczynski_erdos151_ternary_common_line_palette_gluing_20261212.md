# Exact ternary palette gluing across one shared direction

December 12, 2026. The [four-relation result](https://github.com/eliottcassidy2000/math/blob/f558c3d7b8e1dd600bfcfde3c6b069ae2eeaa2dd/05-knowledge/results/kaczynski_erdos151_ternary_four_relations_all_orders_20261212.md) supplies small marked palettes. The theorem below composes them at arbitrarily large relation dimension. It concerns the Erdős #151 edge selector on exponent-three Cayley graphs, not the unrestricted conjecture.

**Theorem.** Let V be the sum of subspaces V_i=L⊕W_i, where L=F3 t and the W_i are in direct sum. In each V_i choose a set of opposite direction pairs S_i containing [t]. Suppose each Cayley graph (V_i,S_i) has a red/blue coloring with no monochromatic triangle. Then (V, union S_i) has such a coloring. Moreover, if the i-th palette is invariant under translations of a subgroup of index 3^(p_i), the glued palette can be taken invariant at index at most
```
                     3^(1 + sum_i (p_i−1)).
```
Consequently ordinary blocks using one phase can be attached in any number to a single two-phase block without increasing its nine-phase budget. The result iterates along any tree built by such one-line joins (the shared chosen direction may change at a later join).

## 1. The seam states form a regular six-element orbit

A pure t-line is a triangle. Its legal two-color word has one minority edge, specified by its start position in F3 and its color in F2. Thus the legal words form a free transitive orbit of H=F3×F2: the first coordinate translates the starts of edges, the second complements both colors. The two operations commute.

Choose the coordinate x_0 on L. For each block palette let g_i(w_i)∈H be the word on the t-line above w_i, expressed as minority start and color. In a coset of V_i, the outside W_j coordinates w_j (j≠i) are fixed. Translate the i-th palette along t and complement it by the single constant element
```
                         sum_(j≠i) g_j(w_j).
```
These are genuine operations on that whole coset, so its internal triangles remain valid. On the line at (w_1,…,w_k), every block now reads exactly the same state, sum_j g_j(w_j). The prescriptions therefore give one well-defined physical edge coloring. In particular we did not forget which start position was marked, nor reconcile independent per-edge minima.

All triangles belong to a single block. Indeed their three oriented steps sum to zero. A nonzero W_i component must occur in at least two of the steps; with only three steps it cannot occur in two different W_i. Common-line steps belong to every block. This proves the theorem. Conversely any coloring of the whole graph restricts to every block, so the existence test is exact under the stated directness condition.

## 2. The phase budget keeps one common coordinate

Let φ_i be a surjective linear phase map giving the i-th palette. Since the t-line is not monochromatic, φ_i(t)≠0. Choose phase coordinates so φ_i(t)=(1,0), and write φ_i(w_i)=(a_i(w_i), b_i(w_i)), with b_i in F3^(p_i−1). At a fixed b_i, the t-word has minority position q_i(b_i) and minority color e_i(b_i) in the phase coordinates. Therefore in the physical start coordinate its two marks are
```
               g_i(w_i) = (q_i(b_i(w_i))−a_i(w_i), e_i(b_i(w_i))).
```
For an edge from (x_0,w_1,…,w_k) in block i, the transported first phase read is
```
               x_0 + sum_j a_j(w_j) − sum_(j≠i) q_j(b_j(w_j)).
```
Its remaining phase read is b_i(w_i), and the optional color swap is sum_(j≠i) e_j(b_j(w_j)). Thus the full answer is determined by the one shared **linear** phase x_0+sum_j a_j and all the transverse linear tuple reads b_j. Their combined dimension is at most 1+sum(p_j−1), as claimed. In the one-two-phase-block case the index bound of nine is sharp whenever that block has no nonvanishing linear character: restriction to that block would otherwise give an index-three invariant palette there.

## 3. A family with arbitrarily many independent relations

Take k copies of the first seven-direction, rank-four exceptional core, joined along any one selected direction t with complementary summands in direct sum. There are 1+6k selected directions and rank 1+3k, hence relation dimension 3k. The union is K4-free: every triangle lies in a block, so a K4 containing a non-seam edge must lie wholly in its block (each third vertex forms a triangle with that edge); a K4 on the seam is impossible. The theorem applies, giving #151 at unbounded relation dimension and degree. It is not a Cartesian product of the listed blocks: the full t-lines are identified.

For #151 take the red spanning graph and add the original edges not in any triangle. It remains triangle-free and hits all nontrivial maximal cliques in an edge, so an independent set of size H(n) leaves a transversal of size at most n−H(n).

## The gluing distinction

The exact reason a one-direction ternary seam works is **not** that the adjacent palettes have the same number of states, but that *all* six legal seam words carry the same regular abelian action induced by physical transformations of each whole patch. Adding the other blocks' state is then a consistent gauge. For larger seams the extension is conditional: the same formula works if the allowed boundary words under consideration all lie in one common regular abelian orbit of whole-patch symmetries. Without that condition it need not repair them, as two protected directions can have distinct extension types. No absolute-shtuka construction follows, but this is a finite test for an actual coherent transport rather than a count of comparisons.

Three archival inputs: [Lucas and Collatz unit-minus-one clocks](https://github.com/eliottcassidy2000/math/blob/f17bc9393834e36f1aeca69f75759e4981bdcd57/05-knowledge/results/collatz_lucas_monotile_discrepancy_20260930.md) for separating a cyclic translation from its auxiliary bit; [the exact three-cuff integral frame](https://github.com/eliottcassidy2000/math/blob/57e25b1fc7a212ea54e1964894e359a72e0109f7/05-knowledge/results/kaczynski_pants_cuff_depth_lattice_exact_hexagonal_height_20261211.md) for keeping one line coordinate through gluing; [two-port complement and re-marking](https://github.com/eliottcassidy2000/math/blob/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5/05-knowledge/results/fresh_remarking_quotient_and_divisor_arrangements_20261026.md) for using an actual symmetry action on all local data rather than an unmarked quotient.
