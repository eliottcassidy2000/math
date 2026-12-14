# Eight taps for an unmarked compacted deletion on the 58-label shape bank

Fix the cap-14 mode-2 shape bank and the trusted seven-bit Rule 90 window at depth 44, offset 3. A fixed tap list reads low, middle, and high half-gap bits (tap ID is 3i+b). Exactly one tapped bit vanishes. The remaining bits are passed in order, **compacted without a padding symbol**. The encoder and decoder both lack the deleted address. The decoder gets the trusted window and one checksum bit, not the surviving raw word.

**Eight taps are necessary and sufficient.** One optimal list is `3,4,7,75,90,134,165,166`. On its seven surviving bits in physical order, read the binary word as an integer. The checksum is 1 on
```
16, 39, 51, 55, 64, 72, 80, 99, 103, 106, 113, 114, 115, 116, 117, 118, 119, 120, 121, 122, 123
```
and 0 otherwise. Its two sides distinguish every collided shape pair even when the two candidate shapes delete at different positions. No-erasure support can be added separately by testing the longer input word and using an ordinary collision coloring; the decoder in that case can be told whether any deletion occurred. The eight-tap theorem itself assumes exactly one deletion.

For the **fixed suffix diagnostic**, rather than full shape, the fully blind compacted-deletion cost is exactly three at 58 labels, using 43,84,127 and AND as in [Weil's reported encoder](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md). Every conflicting pair has one endpoint 111 and the other 001 or 100, so the answer remains opposite *across* deletion positions. At 57 labels (depth 44, offset 1, width 10), the same fully blind diagnostic requires **exactly eight**, at taps `0,1,4,23,49,164,165,166`, although six work when the decoder knows the missing address. The replay checks 721,764 seven-tap banks at 57 and separately checks every smaller bank.

## Equality graph and proof of the finite minimum

For each pair (x,y) with the same trusted window and different requested output, let A and B be the sets of all compacted words obtained by deleting one of the taps at x or y, respectively. Any A-word must receive the opposite checksum from any B-word. This uses the complete bipartite conflict graph A×B, not just the pairs arising from identical deletion positions. There may be loops when A and B intersect. Conversely, a bipartition of the union of all these constraints is exactly a checksum: for each two-element trusted fiber each original shape always emits its own color, independent of the erased address. Fibers in these banks have size at most two; when the diagnostic agrees on a fiber it needs no checksum there.

To test A×B it suffices to keep the two stars to one chosen A-word and one chosen B-word. Their opposite-color equations already force all A-words equal and all B-words opposite. The replay solves those equalities with parity union-find. This is a marked bipartite matrix: slot compression reindexes the entire suffix of a read, so a match based only on same-coordinate Hamming distance is a lower bound, not a decoder.

At 58 there are 20 collided pairs. Some differ exclusively on {3,4}, others exclusively on {165,166}. Both positions in every such pair are compulsory. Deletion at the same position already imposes projected Hamming distance at least two on every collided pair; using that necessary filter leaves 160 six-tap and 71,952 seven-tap candidates. None passes the two-star test. At 57 there are 12 diagnostic conflicts and the compulsory positions are {0,1,165,166}. Every permitted bank of at most seven taps fails the same test. Since compaction is address-oblivious we enumerate smaller supports directly rather than assume adding a new tap is harmless.

## Channel distinctions

- [Marked known loss](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md): six taps suffice for the 58 shape.
- [Polarized permanent-slot defaults](https://github.com/eliottcassidy2000/math/blob/0320ff383f3eaa2e30e3d3e02ccee2f09aa0f473/research/fermat_gilbreath_cap14_polarized_blind_erasure_20261214.md): six also suffice without revealing the address when the acquisition layer can pad different slots by preset 0 or 1. That is **not** the compacted word used here.
- [Named Pascal masks](https://github.com/eliottcassidy2000/math/blob/814c7cb560770ae3d05eab820f8f4e75d575e5b4/research/heraclitus_gilbreath_three_erasure_pascal_radius20_20261214.md) preserve where a lane sat; the present cross-deletion graph is what replaces that indexing data. This classifies an exact finite recovery interface, not the actual-prime wall or transport through arbitrary older gaps.

On the displayed 58-label support, degree three is necessary and sufficient. One cubic is the XOR of the monomials with submask IDs `16,18,24,26,35,42,44,64,65,66,67,80,82,97,98,104` in the seven-bit compacted word. The same deletion-crossed comparisons give an inconsistent linear system for monomials up through degree two. This is a degree claim for this support, not for every optimal list.

[Executable replay](https://github.com/eliottcassidy2000/math/blob/main/research/replay_gilbreath_cap14_compacted_deletion_both_sides_blind_20261214.js).
