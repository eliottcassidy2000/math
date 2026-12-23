# 000127 — exact multiscale permutation distance at a prescribed number of moved rows

Cycle 168/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000127-permutable-prp-from-owf/README.md) and the ordinary rectangular counting and hypergeometric pairing subsections of [counting.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000127-permutable-prp-from-owf/tex/counting.tex). The construction counts dots in dyadic rectangles at all row and column scales. This note is pure finite permutation-grid distance, not an extension of any key-management or cipher construction. Other proofs and formalization not audited.

## Metric and theorem

Let N=2^n. For permutations π,σ let m=#{r:π(r)≠σ(r)} and let d be the number of dyadic rectangular counts that differ, summed over all ordered pairs of dyadic row and column levels including the finest cells. At m=0 d=0; m=1 is impossible. For all feasible m≥2:
```
 min d = 2m       when m is even;
 min d = 2m+8     when m is odd.
```
The odd case necessarily has n≥2 and m≤N−1. This asks about pairs of permutations with given displacement cardinality, unlike Weil's [mean one-transposition footprint extrema](https://github.com/eliottcassidy2000/math/commit/3095a775d3e66179227bff72ea404dfd190a5d5b).

## Proof and equality structures

At the finest levels there are exactly 2m changed entries. Write τ=π^(-1)σ on rows, so that σ(r)=π(τ(r)); its nontrivial cycles account for moved rows. At the row-parent, column-finest level, each column whose dot moves between two distinct row-sibling pairs contributes exactly two changed counts. This equals twice the number of edges r→τ(r) crossing row-sibling pairs. Similarly the row-finest, column-parent charge is twice the number of such edges crossing the sibling pairs of π(r),π(τ(r)). These are separate level pairs. Any odd cycle of length≥3 has to cross each of these partitions at least twice. Thus odd m has ≥8 extra counts, while even m has none forced.

For even m=2h, equality means no crossings on either side. Hence the moved rows are h disjoint dyadic sibling pairs, transposed within their pairs, and π maps each to an entire column sibling pair. Counts on every coarser level then cancel, proving sufficiency.

For odd m=2h+3, equality requires exactly two boundary crossings in each respective pair partition. There is exactly one odd cycle, and it visits exactly two sibling pairs, so it is a three-cycle. Every other nontrivial cycle is a paired transposition, with aligned column siblings. The three-cycle must occupy three indices of a common dyadic grandparent block of four rows: otherwise row-grandparent, column-finest would contribute more. Its old columns also occupy three of a common four-column grandparent block. In each block there is a unique singleton of its occupied indices (the one not accompanied by its sibling). Let r be that singleton row and c the row whose OLD dot π(c) is the singleton column. At the mixed parent-parent scale, the singleton-row/singleton-column count changes iff c equals exactly one of r and τ(r). Thus all four parent-parent entries cancel iff c=τ^(-1)(r). This is the sole permitted relative phase. No other levels can contribute, since every axis above the parent contains the whole three-cycle. Such a local triple is always available inside a four-block; the other h transpositions fit into the N/2−2 remaining sibling pairs on each axis. This realizes every feasible odd m.

## Exact numbers of ordered minimizing pairs

For even m=2h including h=0, choose h row sibling pairs and h column sibling pairs, match them and choose their old orientations; all untouched rows can map bijectively to untouched columns. The count is
```
 C(N/2,h)^2 h! 2^h (N−2h)!.
```
For odd m=2h+3 choose a four-block on each axis and omit one child in each: N choices per axis. Choose the h remaining sibling pairs outside those blocks; two orientations of the three-cycle and two old-column matchings for its two nonsingleton columns survive the phase constraint. The count is
```
 4 N² C(N/2−2,h)^2 h! 2^h (N−2h−3)!.
```
At N=4 an exhaustive 24² ordered pairs gives by m: (0, cost0, count24), (2, cost4, count16), (3, cost14, count64), (4, cost8, count8). These agree exactly. The proof is all n and includes the boundary cases.

## Archive joins and next target

- [March tournament-wavelet skip hierarchy](https://github.com/eliottcassidy2000/math/commit/c8eb4fdedcb93257970a620d7a674ca77c0ef93a): our metric retains scale-resolved rectangle differences rather than just total moved rows. Equality of all coarse layers can coexist with fine details, but an odd cycle necessarily raises two separate parent layers.
- [October THM-4690 signed ROOT sibling-pair ledger](https://github.com/eliottcassidy2000/math/commit/044e5bdf472c1c8c41ba4c66beec792083ecbcf1): the named sibling terms differ from arbitrary pair contributions. Here sibling pairs admit genuinely zero-coarse-cost transport; the singleton row/column phase is the minimal obstruction. This is not an equality of the two transports.
- [March S271 translucent transitive metagraph / permutohedron](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49): transitive orderings are permutations, and one adjacent swap is a neutral arc flip. Our metric is different from adjacent inversion length; the minimizing odd move is one three-cycle with a constrained dyadic phase and paired relabels. Thus a coarse permutation-name distance cannot substitute for the complete hierarchical marked ledger.
- Weil's exact single-transposition law is a direct companion: the local four-cell change has cost 4ab when the two sides separate at a,b levels. The new multicycle result handles cancellations between several such changes, which cannot be inferred by summing single-swap costs.

Next mathematical question: fixing π rather than optimizing it, characterize the first odd displacement tariff from its row-parent/column-parent incidence multigraph. This may read named tournament relabeling constraints while distinguishing them from H(T). No open conjecture claimed solved.
