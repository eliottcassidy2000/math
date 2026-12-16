# The two-colour handoff has exact adaptive one-lie cost 2m+2

The [two-colour cap handoff](https://github.com/eliottcassidy2000/math/blob/80b66e287898899ca1f20efc4baf09de8681ff6c/research/gilbreath-two-colour-handoff-universal-vs-positive-syndrome.md) gives clean universal depth 2m and, for m=8, fixed one-error budget 21. With adaptive binary XORs and one wrong reply, the exact universal budget is **2m+2**, or **18** at m=8. For m≥2 there is no repeated parity form in the algorithm. These are abstract stencil reads: the result does not assume every XOR can be implemented by a distinct modular table cell.

## Upper bound: only the vulnerable flips matter

Read the 2m coordinates once, forming provisional x. The possible true inputs are x and its neighbors obtained by flipping one coordinate. Let V be the set of coordinates whose individual flip would change the classification z⊆b.

Choose two parity forms whose coefficient is 1 on every coordinate of V. Compare each reply to the parity of x in that form. Output the opposite of the provisional classification iff **both** replies disagree. If x is correct, at most one reply can disagree. If x is incorrect, the unique error was spent in the first 2m reads. Both checks then disagree for a vulnerable flip, and can be chosen not to both disagree for any other flip.

For precision, if |V|≥2 use supports V and V∪{j}, with j outside V. If |V|=1 use V∪{j} and V∪{j'} for distinct outside indices. In each case their intersection is exactly V; they are distinct from all prior coordinate forms and each other. If V is empty, stop. The outside indices exist for m≥2: a safe block exposes at most one vulnerable bit, and an unsafe input exposes only the two bits of its unique violating block, or none if there are several. For m=1 the same bound holds if parity-form repetition is allowed; if each of the three nonzero forms may be asked only once, no one-error protocol is possible.

## Lower bound: remove the last two queries

This part holds for any binary test. In a one-error protocol of worst-case depth d, follow just the first d−2 *honest* replies. All inputs consistent with that prefix must share the output. Indeed, if two such inputs needed different answers, their remaining binary subtrees have depth at most two. Pad to depth two if needed. Each input can generate three distinct length-two suffixes: its honest suffix and the two transcripts whose first lie is at position one or two. This holds even with feedback because the first mismatch with the actual input is recoverable from its transcript. Two sets of three in a universe of four must intersect, making correct decoding impossible. Hence the truncated honest tree is a clean protocol of depth ≤d−2.

Apply the exact denominator test for the clean stencil. Its uniform acceptance measure 3^m/2^(2m) cannot be represented as the sum of uniform measures of accepting affine leaves of rank at most d−2 unless d−2≥2m. Together with the strategy, this closes the adaptive cost. The result applies to the finite handoff, not a later prime-wall stage.
