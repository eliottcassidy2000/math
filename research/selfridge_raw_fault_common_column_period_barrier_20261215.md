# A single common column period already rules out nine raw-fault bits

**Proved in the four-block, fixed-tree CRT clock model.** Assume the two marginals are trusted, data are the 480 named off-tree edges, and the goal is to repair their values after one false raw cell. In the endpoint-potential formulation, each edge of a K_(9,16) block has label row potential XOR column potential. All data-edge labels must be distinct and nonzero, and none may equal a forest-edge label. Forest labels may coincide across the blocks. This is not the returned-frame fault model of the [systematic fan-in frontier](selfridge_crt_clock_systematic_fanin_frontier_20261215.md).

A construction with nine bits, if it exists, **cannot have a single common nonzero period of the column sets in even three of the four blocks**. The common-column-subspace obstruction is only the special case with a four-dimensional period group shared by all four blocks. Ten bits suffice, so the result is exact within this broader periodic subclass.

## Rectangles force within-block injectivity

If two row potentials coincide, the corresponding two rows form a whole K_(2,16) of labels repeated within the block, forcing its entire edge set into the tree. The same argument excludes equal column potentials. If two disjoint edges have equal labels, the other pair of opposite rectangle edges also have equal labels by the four-corner XOR identity. All four edges would have to be inside one tree, impossible. Thus each of the 144 labels in a block appears exactly once there.

## The period read survives across blocks

Let δ≠0 be a common period of the column sets of m named blocks. Each of their full edge-label sets is δ-invariant. If a label of a new periodic block appeared in a previous periodic block, its δ-partner must have appeared there too. In the new block both edges corresponding to that pair are forest edges, with the same row and a pair of columns exchanged by δ. For each of its eight column pairs, at most one row can supply a fully repeated pair: two rows would put a four-cycle in its tree. Therefore each periodic block counted after the first loses at most 16 new labels. This argument uses a single translation, no linear-subspace or affine-coset assumption on the column sets.

Add the nonperiodic blocks last. Each can lose at most its 24 tree labels. Hence at least

    576 − 16(m−1) − 24(4−m) = 496+8m

distinct labels are needed overall. For m=3 this is 520; for m=4 it is 528. Both exceed the 512 labels of a nine-bit signature. For m=2 the lower bound is 512, with rigid equality: the first two share exactly 16 labels, every one of the eight column pairs in each supplies a fully repeated pair, and every tree edge of each remaining block repeats a label in an earlier block. The whole nine-bit space must be used, so zero would have to be a forest signature. These conditions are necessary, not a construction.

Ten-bit sufficiency uses a separate two-bit block tag, distinct four-bit row addresses, and all four-bit column addresses, with nonzero row addresses excluding zero on data edges. Put block and row coordinates in the row potential and column coordinates in the column potential. It works even when each column set is a coset of one common four-dimensional subspace. The pooling algebra can realize arbitrary forest-edge signatures: assign the desired endpoint-XOR signature to each tree edge and use its coordinates as the forest pool membership bits. Data-edge signatures are then the XOR along their unique tree paths.

The older [graphic Pascal seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/db632d03e3ac8bb117218dae5e26a9612adbe1c1) separates a physical cut from the code on its outputs; the [graceful exchange archive](../05-knowledge/results/graceful_square_exchange_20261019.md) similarly retains the actual allowed moves when quotient labels agree. Here the forest condition, not just counting repeated colors, is what rejects the common period. The unrestricted nine-bit raw-fault question remains open in this result.
