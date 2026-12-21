# Doubling the anchor-free mod-four certificate by exact overlapping tensor tiles

The [8192-gap mod-four linked-wheel certificate](gilbreath-mod-four-8192-wall-no-raw-anchor-linked-wheel.md) extends to **16384** gaps, with the same reset depth 64, global cap 43 (the actual maximum), no raw anchor, and a 3–5–7 wheel only on the first 18 endpoints. We use four overlapping tiles, with exact shared-boundary rather than independent global path assumptions.

## Tiling theorem
For any absolute-difference tape of length N, row R's value at index i depends exactly on the contiguous input interval [i,i+R] of length R+1. Partition row R into disjoint intervals [a,b] and solve its coarse-data certificate on the input tile [a,b+R]. The lower chart restricts to that tile without changing any of its cells, because their full ancestor cones lie inside it. If each tile certifies every intended row-R cell binary under every compatible integer input, the full row R is binary under every compatible global tape. There is no need to assume independence of the tiles: the restriction of the same global lift is admissible in each local problem. Even if their locally possible tapes disagree on overlap, a local universal assertion remains valid. Only the tile containing index zero must additionally certify the early wall rows.

Adjacent input tiles share exactly R addresses when their row-R outputs are consecutive disjoint intervals. This is the natural minimal geometric overlap for complete ancestor cones: omitting any shared input would leave at least one designated output's R+1 ancestor interval uncovered. It is not a claim that R extra measurements are information-theoretically necessary if one already has other certificates.

## Exact 16,384-gap certificate
Starting prime is 3, endpoint is 180533. Supply positive half-gaps bounded by 43, situated lower residue chart modulo 4 through depth 64, and the linked 3–5–7 endpoint wheel for the initial prefix. The exact same prefix right-diagonal algorithm as before, now with cap43 and 18 gaps, gives one surviving history; in particular its first 18 raw values are forced by the coarse data. They may be used as *derived constraints* in the first tile, not supplied anchors.

Use the [pair consistency](gilbreath-two-shore-pair-consistency-single-cap-bit.md) algorithm with mod4 and cap43 on four tiles:
```
tile start   input width   row64 output width   nonbinary output domains
0                4160            4096                    0
4096             4160            4096                    0
8192             4160            4096                    0
12288            4096            4032                    0
```
Their output indexes partition [0,16319]. The first tile also certifies all 65 early left-wall entries (rows 0..64) ≤1 using just the derived prefix. The other tiles' own early left walls need not be small, because they do not sit next to prime 2; only their shared global reset row matters. Therefore every compatible integer tape has the correct leading wall through the whole 16,384-gap cone. All inputs are from the actual prime lower chart, but no exact raw gap magnitude or prime-position anchor is required.

The four queue visit counts were respectively 977,087; 1,001,812; 1,013,999; 932,186. The independent local state memory is proportional to tile width, not to total tape length. Repeating the complete block proof only needs raw lower colors on each tile, and the intersection geometry is explicit.

## Arithmetic tensor interpretation
Each tile is an ancestor triangle, and adjacent triangles share exactly the same named collar. The exact pair domains are the local comparison tensor; the proof reuses a collar rather than multiplying separate marginal probabilities. On the output row we only need a universal property (binary), so no global join is necessary: restriction of any actual lift is one of the local lifts, and every local lift passes. For reconstructing an arbitrary signed wall or a witness tape, by contrast, shared overlap choices must be glued explicitly. This distinguishes universal certification from existential realization, precisely the issue in the prior ordinary-Aut network section tests.

The arithmetic prefix wheel forces the origin's cap; the pair tiles force the late reset. Neither alone gives the wall proof at this precision. This is a doubled finite certificate, not a proof of a uniform reset bound or an infinite prime-gap cap.
