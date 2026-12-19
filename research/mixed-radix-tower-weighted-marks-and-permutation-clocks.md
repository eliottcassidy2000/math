# Mixed-radix tower carries can cross ternary levels with the right mark

The [single marked vertex](https://github.com/eliottcassidy2000/math/blob/454883422fd08e42eeff1315a020442576e5126a/research/mixed-radix-tree-automorphism-tower-binary-run.md) blocks at the first ternary level, because the mark and its complement have unequal orbit sizes. An ordered partition mark gives an exact replacement rule. It also makes clear that the obstruction is **the comparison between marked blocks**, not ternarity by itself.

Fix a node of arity b above b identical descendant trees having a leaf action W. Partition its b children into named blocks of sizes s₁,…,s_t, and allow all permutations within each block, but not between blocks. On the leaves below the node use the action
```
U = W^b ⋊ (S_(s₁) × … × S_(s_t)).
```
Attach S_k at each leaf, k≥7, as in the earlier construction. Write a_s for the number of named blocks of size s. Then the full first automorphism step at this node has permutation action
```
W^b ⋊ ∏_s (S_s wr S_(a_s)).
```
In particular it adds exactly ∏_s a_s! to the order. All ways of swapping equal blocks are admitted at once; distinct block sizes cannot be swapped. If all blocks are singleton, the first step restores the **whole S_b**, including at b=3, not merely a binary symmetry. If the arity is even and the partition has two equal blocks, the added comparison is one swap bit; for three equal blocks it is an S₃ control rather than a single bit.

To prove it, the attached alternating socle is characteristic and self-centralizing, so the automorphism group is induced by the permutation normalizer of U on the leaves, exactly as in the single-vertex proof. Its orbits are the sets of s_i descendant copies, of sizes s_i|L|. Each has the full rooted action with top arity s_i (omit s_i=1). Its normalizer inside its own symmetric group is itself, by the distinct orbital-valency test from the earlier proof. The only new choice is to permute entire orbit sets of equal size. Identifications that send their actions onto each other exist because they have identical marked-free trees; once fixed, any additional identification differs by an internal normalizer. This yields precisely the displayed wreath factors and the exact index.

**One more step can mix different original block sizes.** The first-step orbit for a size s has size s a_s |L| and is itself the full two-level rooted action with leading arities (a_s,s), omitting ones. Hence the next step may exchange two such orbits exactly if their resulting leading arity lists coincide, not merely their leaf counts. Necessity follows because a conjugacy preserves the orbital valencies and thus the whole prefix hierarchy; sufficiency is the identical model. For example, with b=4 and named block sizes 1,1,2, the first step gives two identical size-two orbit actions, now arising from different original marks. The second step swaps those, giving the imprimitive S₂ wr S₂ on the children, and the tower stops there because that single full rooted action is self-normalizing. This example gives two genuinely new stages without making the four children fully interchangeable.

These identities give a marked permutation dictionary for carries, including a ternary pass and a delayed second swap. They do not produce finite centerful tower loops.