# One tile-side inequality closes the Mondrian contact diagram

Use the published 24 labeled rectangles in the fixed 16128 by 13200 box. Preserve the named positive-length side contacts and side-to-coordinate incidences. Write (x) for physical horizontal coordinates and (z=y/2) for half-height coordinates. Let (a,b) be positive integer moduli for all authentic widths and half-heights, respectively.

**Exact rectangular rigidity region:** no distinct layout exists iff **(a\ge2688) and (b\ge1650)**. In the rigidity region, the directed pinning certificate below uses 26 comparisons from named contacts and just **one** independent positive tile-side inequality: the width of tile 20. It does not need a height-positivity inequality. The two axis certificates use 14 and 13 comparisons, respectively, and these counts are sharp in the directed short-edge model at the corner (a=2688,b=1650). This is not a claim that reading one tile supplies all residues.

This separates the segment-only result in [the full equal-modulus ladder](https://github.com/eliottcassidy2000/math/blob/b840db3753809c67e214c7b4463ef12dda8244eb/research/mondrian-24-area-threshold-all-mark-moduli-and-contact-flip.md) from the short-tile-edge formulation in [the dyadic pinning bank](https://github.com/eliottcassidy2000/math/blob/f87c3e309e045c98c3b1a4befa0bb385cb0200ad/research/fermat-mondrian-24-shortest-dirichlet-pinning-banks.md). The coordinates and tile numbering are from [the published layout](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle).

## Proof

Every coordinate belongs to a tile-side path connected to an anchor. By telescoping the congruences for the sides, an (x) coordinate changes by (a u_i) for integral (u_i), and a (z) coordinate by (b v_i) for integral (v_i). Both boundary shifts on each axis are zero. A horizontal contact of tiles (i,j) requires the left endpoint of (i) to be strictly left of the right endpoint of (j), and conversely. Vertical contacts give the two analogous height inequalities. A tile width gives its own left-to-right inequality. In either case an edge (s\to t) of original gap at most the relevant modulus enforces a nondecreasing integer shift: one unit of decrease would leave difference at most zero.

The following edges are exactly the union of two boundary-to-boundary paths on each axis (common sections included once). A vertex can sit on either path; both endpoints have shift zero, so the vertex's shift is zero. The largest gaps are 2688 on (x) and 1650 on (z).

### The 14 horizontal comparisons

| From | To | Strict inequality from |
|---:|---:|:---|
| 768 | 2048 | contact 2:15 |
| 2688 | 3456 | contact 4:16 |
| 2048 | 2688 | contact 4:15 |
| 3456 | 5040 | contact 5:6 |
| 5040 | 6888 | contact 7:8 |
| 5376 | 7168 | tile 20 |
| 6888 | 9408 | contact 13:16 |
| 9408 | 11088 | contact 13:17 |
| 11088 | 12663 | contact 11:14 |
| 12663 | 14588 | contact 9:12 |
| 0 | 768 | contact 1:23 |
| 2688 | 5376 | contact 16:19 |
| 7168 | 9408 | contact 16:21 |
| 14588 | 16128 | contact 7:10 |

### The 13 half-height comparisons

| From | To | Strict inequality from |
|---:|---:|:---|
| 315 | 665 | contact 4:5 |
| 665 | 1065 | contact 6:7 |
| 1065 | 1641 | contact 8:9 |
| 1641 | 2409 | contact 11:12 |
| 2409 | 3465 | contact 8:13 |
| 3465 | 4125 | contact 15:16 |
| 3945 | 5225 | contact 14:18 |
| 4125 | 5775 | contact 15:19 |
| 5225 | 6105 | contact 17:22 |
| 0 | 315 | contact 2:3 |
| 2409 | 3945 | contact 12:14 |
| 5775 | 6600 | contact 20:23 |
| 6105 | 6600 | contact 20:24 |

The converse has independent single-axis witnesses. For (a\le2687), move (x=5376,7168) both to the left by (a), as in the equal-modulus ladder; the other axis does not move. For (b\le1649), move (z=3465,4125) both upward in coordinate value by (b) (this is the full-height 6930/8250 move at step (2b)). The latter witness is the upward-in-coordinate move in [the full-height cutoff](https://github.com/eliottcassidy2000/math/blob/8eb22a8627f8520a480d04f16e6871eb0e5203bf/research/mondrian-24-sharp-congruence-stability-all-scales-and-free-boundary-veto.md). The witnesses keep the fixed box and named side contacts. Tile 19 loses width at (a=2688); tile 19 also loses height at (b=1650) under the second move.

## Why the certificate sizes are sharp

For two-sided boundary pinning by these short edges, each of the (k) internal coordinates requires at least one incoming and one outgoing comparison. Only an internal-to-internal edge can serve twice. The maximum savings over (2k) is the size of the matching from the outgoing copies to the incoming copies in the bipartite split graph (if several chosen edges can double-serve, choose one incoming and one outgoing edge at each coordinate; the edges chosen *at both ends* form a matching, and each accounts for one saving).

On the width axis at 2688, 14588 has no internal short successor, and the only internal short successor of each of 6888 and 7168 is 9408. Thus at most 10 of the 12 outgoing copies can match. On the half-height axis at 1650, neither 5775 nor 6105 has an internal short successor, so at most 9 of the 11 outgoing copies can match. The displayed banks are optimal. Among *named-contact overlap inequalities* (the two cross-endpoint comparisons per contact), no short edge leaves 5376 at 2688; the tile-20 inequality provides this missing edge. So at least one independent tile-side comparison is needed if contact inequalities and tile positivity inequalities are the permitted generators. This minimality statement does not address nonlinear proofs or other classes of inequalities.

## Reproduction

For each ordered tile contact transverse to the current axis, put in both cross-endpoint arcs and include each direct tile-side arc. Delete arcs longer than the modulus. To verify the lower bounds above, inspect the outgoing internal arcs at the listed vertices. To obtain the tables, discard all direct tile arcs except tile 20 on width, choose a maximum matching on the internal out/in copies, and fill the unmatched slots using one allowed incident edge each. This is the path counterpart of a cut certificate: potential differences are integral, a short inequality forces a sign, and contractions are unnecessary once both boundary paths are present.

The cut characterization in [the sparse residue-read proof](https://github.com/eliottcassidy2000/abstract-structures/blob/11724ed80d8235211961fbcf53540d736492a839/research/mondrian-24-sparse-residue-reads-versus-directed-certificates.md) now transports its exact 12 / 15 / 24 read budgets from modulus 8192 to the entire rigidity region. Sufficiency propagates the authentic chart along the read graphs and invokes the certificate above. Necessity uses the same one-unit seam rivals, whose changed side residues are nonzero for every modulus in this region. Outside this rectangle even all 24 correct reads cannot certify the original layout.
