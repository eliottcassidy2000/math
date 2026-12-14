# Exact one-bit erasure budgets for a transported suffix hazard

Fix the 58-label cap-14 mode-2 shape bank and trusted Rule 90 block (width 7, depth 44, offset 3). A mixed tap 3i+b reads bit b of half-gap i. The decoder knows the trusted block and the supplied predecessor, if any, and the missing tap; the encoder gets just the surviving tapped bits and the missing tap. It must output one bit **without** using the old gap or the trusted block. The decoded output is the successor flag and the earlier hot-trial set.

[Euler's fixed-suffix case](https://github.com/eliottcassidy2000/abstract-structures/blob/a7ebfb6a178923f1e0c09e521a1e1ceda29bfe2b/cards/marked-ray-escape/gilbreath-suffix-decision-mixed-bit-erasure-checksum.md) is the first row. Use the [predecessor transfer law](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) to form the union of conflicts **across same-input contexts**: join two shapes in the same trusted fiber if some common allowed context makes their outputs differ. This gives the exact separation graph for a uniform checksum; different pairs need not have a common witness context. For the jointly wheel-admissible row, include no predecessor as a context. CRT includes disagreements persisting beyond the finite saturation threshold. No assertion that every wheel-admissible strip occurs among actual primes.

| Allowed contexts | Collision edges | Minimum clean taps, arbitrary bit | Minimum taps after one known erasure, arbitrary bit | Minimum taps after one known erasure, XOR |
|---|---:|---:|---:|---:|
| Fixed suffix only | 6 | 1 | 3 | 3 |
| One jointly admissible predecessor of full gap ≤14, without requiring mode 2 at the join | 7 | 2 | 4 | 4 |
| Any jointly admissible predecessor, or no predecessor | 17 | 4 | 6 | 8 |
| Any positive predecessor, or no predecessor | 19 | 4 | 6 | 8 |
| Any common right-edge continuation with entries in 0..7, including empty | 11 | 2 | 4 | 4 |

The middle rows are a cost of transporting the output, not of reconstructing every shape. For the capped-admissible row the table, as defined, requires an attached predecessor (does not also include the no-predecessor case). The unrestricted and wheel-admissible conclusions both have the same six-tap arbitrary witness `(3,4,78,90,165,166)`. The wheel-admissible eight-tap XOR witness is `(0,3,4,22,57,105,165,166)`; the unrestricted predecessor witness is `(1,3,4,51,68,80,165,166)`. The capped-admissible XOR witness is `(24,26,165,166)`. The choice of XOR is allowed to depend on the erased tap, not on the predecessor.

## Forced endpoints and the fault boundary

In the 17-edge wheel-admissible transport graph, pairs (4,5) and (9,10) differ only at taps 165,166; pairs (55,57) and (56,58) differ only at 3,4. These are shape indices in the canonical shape-generation order. Thus all four endpoint taps are compulsory in any one-erasure solution. The four pairs also make **one unflagged wrong bit impossible in the seven-cell chart even with all 171 taps**: radius-one balls intersect for a transported conflicting pair at distance two. Losing one whole half-gap is likewise impossible since each of these pairs changes a single half-gap. This is exactly why the fixed-suffix repairs of Euler and Gauss do not transport; it does not contradict Shannon’s moved-window all-shape solution for blind corruption.

## Certificate

With an erased tap known, project onto the surviving tapped bits. A fixed Boolean checksum is a two-coloring of the projected conflict graph, and a loop is forbidden. For linear checksums, use signed comparisons in F2: the column of a tap consists of its differences across the conflict pairs and the target is all ones. The solver checks every survivor set. There is a fast common linear criterion: find one coefficient vector x producing the target; every erasure is repairable iff every 1-coordinate of x is in the union of supports of kernel vectors. If coordinate i occurs in some kernel vector, add it to change x_i to 0 while preserving the target. Otherwise x_i is fixed across all representations. The union is obtained from any kernel basis, so one elimination handles every erasure.

The replay branches on a pair that is not yet separated (or not yet separated twice for erasures), trying each remaining tap that contributes. Once all pair-distance conditions hold, it still tests all extensions as needed, including taps that add no pair separation but may change a nonlinear coloring. No smaller arbitrary layout is omitted. For the linear transport rows, every feasible layout must include the four forced taps, so exhaustive enumeration of up to four extra positions is enough. [Exact replay](https://github.com/eliottcassidy2000/math/blob/main/research/replay_gilbreath_cap14_transport_erasure_checksum_20261214.js).
