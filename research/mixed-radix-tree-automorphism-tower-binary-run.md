# Mixed-radix marked tree towers stop at the first nonbinary level

This is a variant of the [tagged binary carry construction](https://github.com/eliottcassidy2000/math/blob/ecd785bd55bb01d24a20de1124803d1e7e5bef59/research/automorphism-tower-infinite-pairwise-different-by-tagged-carries.md), in which every level may have a different arity. Let b_1,...,b_n>=2 be the level arities of a finite spherically homogeneous rooted tree, with leaf set L. Write W for its full rooted automorphism group, v a marked depth-d vertex, and W_v its stabilizer. For k>=7 set
```
G_v = S_k^L semidirect W_v
```
with the action by permutation of leaf factors. Then the **canonical full automorphism tower** of G_v has height exactly the length of the consecutive run of 2s ending at b_d, taken to be zero if d=0 or b_d is not 2. One step replaces v by its parent when b_d=2. If b_d>=3, G_v is already complete. The arities strictly below v do not affect the stopping rule.

This uses the full symmetric group at each level. It is not a claim that all ternary group actions block carries, nor a statement about automorphism groups of ordinary tournaments.

## Turning full group automorphisms into a permutation normalizer

Let A=A_k. The socle of G_v is the product A^L. In fact each W_v-orbit of leaves contributes a minimal normal product of the corresponding simple factors, and any nontrivial normal subgroup meets A^L: otherwise it commutes with A^L, whose centralizer in G_v is trivial. Consequently A^L is characteristic and self-centralizing. As Aut(A)=S_k for k>=7, Aut(A^L)=S_k^L semidirect Sym(L). Restriction from Aut(G_v) is injective, with image exactly the normalizer of the embedded G_v in Aut(A^L). Indeed G_v acts faithfully by conjugation on A^L, an automorphism of G_v must normalize this action, and a normalizer element conversely induces such an automorphism. Thus
```
Aut(G_v) = S_k^L semidirect N_(Sym(L))(W_v),
```
with the canonical conjugation map the inclusion in this common chart. This step is why a normalizer inside W alone would not be sufficient.

## Why the symmetric normalizer sees the tree

For any full mixed-radix tree action on its leaves, the orbitals of distinct ordered leaf pairs correspond to the first differing digit j. Their valencies are (b_j−1) prod_(i>j) b_i, strictly decreasing in j: the j-th is at least b_(j+1) prod_(i>j+1)b_i, strictly greater than the next. A permutation normalizer must preserve orbitals of distinct valencies and hence preserve the nested prefix partitions. Therefore that full rooted group is self-normalizing in the corresponding symmetric group. This remains true for a singleton or after omitting a trivial one-child level.

The W_v-orbits of leaves are the subtree under v, of size prod_(i>d) b_i, and each union of off-path sibling subtrees at divergence level j<=d, of size (b_j−1)prod_(i>j)b_i. Their actions are independent: on each orbit it is a full mixed-radix action, with top arity b_j−1 in a sibling union. The sibling-union sizes are strictly decreasing. The marked subtree has size at most the last sibling-union size, with equality exactly when b_d=2. Thus a permutation normalizer preserves each orbit, except for potentially swapping those final two in the binary case. Each preserved orbit action is self-normalizing by the orbital-valency test. In the binary case the final two carry identical actions, and their swap is allowed; together this is exactly W_parent(v). In the other case no orbit can be exchanged and the normalizer is W_v. This proves the full tower claim and the exact cutoff.

For example the leaf arities (2,3,2,2) give two strict steps and then complete at the depth-two mark. The initial binary level is still present in the tree but cannot be reached by the carry. A ternary parent leaves a side orbit twice the marked subtree's size, rather than a second copy of the same size. This is the precise asymmetry that blocks the swap, just as the binary case exposes one extra comparison bit.

Standard alternating-group input: [Wilson, The Finite Simple Groups, §2.4.1](https://beckassets.blob.core.windows.net/product/readingsample/498890/9781848009875_excerpt_001.pdf#page=8). The mixed-radix cutoff concerns this explicit centerless class; it neither constructs nor excludes a genuine abstract loop for arbitrary finite centerful groups.
