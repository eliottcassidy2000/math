# The third square seam is a weighted path on the old components

Extend the [two neighboring seam decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/3b68955a7a5867ff79027a69ded415f155e56165/abstract-concepts/chord-two-neighboring-square-seams-path-components.md), keeping every old edge. This is the unrestricted square-sum board [1,C−1], with A=k², B=(k+1)², C=(k+2)²; for the clipped disk cap see the [separate three-reflection connectivity result](https://github.com/eliottcassidy2000/math/blob/182fdc81e99777de80b5490e41ef4eea6e77c5b6/research/full-chord-square-sum-components-three-reflections.md).

Put d=B−A=2k+1. On [1,B−1], the old A and B seams are a forest of k+1 paths, one per orbit of u:r↦A−r mod d. The two neighboring-seam proof works including both extreme vertices: B−x preserves the old board, and x and x+d join through A−x whenever both are on it. Every new vertex in [B,C−1] is a forced leaf with neighbor C−x∈[1,C−B] in the old board.

Internal C-seam edges have both endpoints in [C−B+1,B−1], an interval of L=k²−3 labels. On residues their reflection is v:r↦C−r. The loopless residue graph with u- and v-edges is a single path: the product vu is translation by 2 modulo odd d, hence transitive, and each reflection has one fixed residue. There are d−1 distinct edges of degree at most two. Contracting the u-edges leaves a path with k slots, one per nonfixed v-orbit. This describes the projected third seam, including exactly which old components it can link.

For k≥4, L≥d, so every slot has an actual representative. For k=3 the interval [10,15] omits only the fixed residue of v, so all three slots still occur. For k=2 no internal nonloop edge exists. Thus the three-seam graph is connected exactly from k=3 onward.

Write L=qd+r. Let η=1 if the fixed residue of v lies among the r extra residue classes in the physical interval, else 0. The two classes in a nonfixed v-orbit have equal occupancy, since reflection preserves the interval. Thus every slot has q or q+1 parallel stitches and exactly (r−η)/2 slots have q+1. Choosing one stitch in each slot is necessary and sufficient to extend the old forest and all forced leaf edges to a spanning tree. There are exactly

    q^(k−(r−η)/2) · (q+1)^((r−η)/2)

such spanning trees, with k internal stitches in each (for k=3 the q⁰ factor is 1). At k=3 the choice is forced; at k=4 there are four choices. This is an exact count of connected repairs with the old marks held fixed. The full three-seam graph still has at least 2k+3 leaves, so it has no Hamilton path. This does not count paths in the full tournament with its unmarked arcs.
