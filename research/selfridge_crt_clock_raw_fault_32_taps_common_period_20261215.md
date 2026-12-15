# Raw-cell clock repair: 32 taps, and a common-period obstruction to nine checks

Use the systematic 576-phase CRT clock: four K_(9,16) blocks, trusted original vertex marginals, 480 named off-tree data reads, and one physical cell changed **before all reads**. [Euler's endpoint-label reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294335817539) says repair syndromes on raw edge (u,v) are sums of vertex potentials. A data-edge syndrome must be nonzero and unique among all edges. Forest edges may share syndromes, including the error-free zero syndrome, because they do not change the authoritative data reads. This model is not the one-wrong-returned-frame model.

## A 490-frame design, with maximum raw fan-in 32

Index blocks b=0..3, rows r=0..8, columns c=0..15. Use the ten-bit label

`L(b,r,c) = (r,c,b XOR low₂(r)).`

It is injective on all 576 raw cells, is a sum of vertex labels in each block, and has zero only at the forest cell (0,0,0). Keep a tree in each block: all nine edges of column zero; for columns 1..8 attach to row b, and for columns 9..15 attach to row zero. This is a tree because every row attaches to column zero and every other column gets one edge. On the 96 total tree cells, pool each coordinate of L as one check. The loads of the ten checks in low-to-high order are

`(32,32,16,4,32,32,32,32,32,32).`

To see the balance: the nine center-column edges per block contribute respectively 4,4,4,1 to the row counts. Outside the center, for each low row bit exactly two blocks attach eight columns to a row bearing that bit. Thus the low pure-row checks have 16+16 taps. For either mixed tag bit, the center contributes 2·4+2·5=18, and the leaf columns contribute 2·7=14. Each pure column bit occurs on eight tree edges per block, totaling 32. In this fixed read basis no choice of tree can drop the maximum below 32 because a spanning tree has to meet each of the eight columns per block bearing a given column bit. This does **not** claim globally minimal fan-in over all potential systems or alternate check bases.

Decoding: use the 480 named bits and original marginals to compute a provisional board by tree peeling; subtract its predicted checksum from the returned checksum. If a tree edge was corrupted, the difference is its label. If a data edge was corrupted, the provisional error is the fundamental cycle of that edge. The XOR of the labels along its tree path equals its own label by the vertex-potential cancellation. Correct only when that identified cell was a data cell, then peel again. No erroneous returned-frame tolerance is claimed.

## Stronger nine-bit obstruction: one common translation period suffices

Every valid block has no two colliding edge signatures. Repeated row/column potentials force a complete two-row/column rectangle into the unread tree. With distinct potentials on each side, any collision joins disjoint edges, and their two opposite corners collide as well by the XOR identity. All four edges would be unread, again a cycle.

Suppose the four column-potential sets (each of size 16) are invariant under translation by the same nonzero subgroup W⊂F₂⁹. This does **not** assume the four sets are affine subspaces or that they share a common four-dimensional direction. Write m=16/|W|. Each block then uses 9m distinct W-cosets in its edge-label set, one translate for each row and each of the m column chunks. A coset shared with a different block forces all |W| edges of that incidence entirely into the unread forest. The same column chunk cannot support a shared coset in two different rows of one block: both rows would have all edges to those |W|≥2 columns unread, a rectangle. Thus at most m incidences per block participate in sharing. At least 8m cosets per block are private. The four blocks already need at least 32m private cosets, and the ambient quotient has exactly 512/|W|=32m slots. Any actual shared coset needs another slot. Without sharing, all 36m are needed. Both are contradictions.

This extends [Euler's common column-subspace obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294362640309) to a single common nonzero period, even with nonlinear column sets. In particular affine column spaces in a nine-check construction would need **trivial intersection of their four direction spaces**. Arbitrary nine-bit systems remain open.

## Archive links

- [Exact/noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) separates returned errors from an input error copied into several frames.
- [Paley dual-code pictures](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/paley-gives-dual-codes.md): the syndrome column is the read; reducing it to its weight hides collisions.
- [Graceful square exchanges](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/05-knowledge/results/graceful_square_exchange_20261019.md): endpoint labels and the tree chosen to carry them are separate constraints. Here a different tree rebalances the raw taps without changing injectivity.
- [Staircase-as-DNA](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/staircase-as-dna.md) supplies the boundary-versus-interior distinction; the constant first column is the named seam, not a count of tilings. No transfer of proposed shape classifications is used.

## Replay

```js
const rows=[];const weights=Array(10).fill(0);
const all=new Map();const treeKey=new Set();
for(let b=0;b<4;b++)for(let r=0;r<9;r++)for(let c=0;c<16;c++){
 const label=r|(c<<4)|((b^(r&3))<<8);
 if(all.has(label))throw Error("collision");
 const tree=c===0||r===(c<=8?b:0);
 all.set(label,{b,r,c,tree});
 if(tree){
  treeKey.add(label);
  for(let j=0;j<10;j++)weights[j]+=(label>>j)&1;
 }
}
if(all.size!==576||treeKey.size!==96||!treeKey.has(0)||Math.max(...weights)!==32)throw Error("budget");
for(let b=0;b<4;b++){
 let A=Array.from({length:25},()=>[]);
 for(const e of all.values())if(e.b===b&&e.tree){A[e.r].push(9+e.c);A[9+e.c].push(e.r);}
 const done=new Set(),walk=i=>{if(done.has(i))return;done.add(i);A[i].forEach(walk);};
 walk(0);if(done.size!==25)throw Error("tree");
}
console.log(weights);
```

## Nonparallel affine columns: a four-cycle gate at the overlap budget

This sharpens the [pairwise-period argument](https://github.com/eliottcassidy2000/math/blob/bcc898d4b2b417821935bf88aba001b4e454f93a/research/selfridge_raw_fault_nine_bits_pairwise_period_barrier_20261215.md) **in the affine-column case**. Let V_i be the four-dimensional direction of block i. The overlap of two blocks is the number of common labels in their two 144-cell syndrome sets. All these labels must occur on unread trees in both blocks, so the overlap is at most 24.

If V_i∩V_j=0, their sum has codimension one in F₂⁹. Split the nine row cosets of the first block into counts a and 9−a across its two hyperplanes, and those of the second into b and 9−b. Two row cosets intersect in one point iff their hyperplane matches. Thus their exact overlap is ab+(9−a)(9−b). To be ≤24, their majority hyperplanes must be opposite, each with at least seven row cosets; the allowed overlaps are 0,9,16,18,23. In particular three pairwise-disjoint direction spaces inside one common eight-space are impossible: their three binary majorities cannot all be opposite relative to that same hyperplane.

**Either some overlap exceeds 16, or the graph of trivial direction intersections is a four-cycle.** In the latter case every pair has overlap exactly 16 and the opposite row-counts on each trivial pair are (8,1) versus (1,8). Proof: the 96 forest incidences have at most 32 labels available after the 480 unique data labels. Counting label multiplicities across blocks gives at least 96 pairwise overlaps, with equality exactly when each forest label occurs three times. If all six overlaps are ≤16, equality holds, and in each block each occupied forest cell contributes *twice* to the other-block overlap counts.

For a pair with nonzero common direction, its overlap has even size in each individual physical row (translation by a common period is a fixed-point-free involution). It also occupies at most one cell in a given physical column of its block: two rows would translate to a second common column, creating an unread rectangle. When such a pair reaches 16, it occupies exactly one cell in every column. For a trivial-intersection pair of overlap 16, the hyperplane formula gives eight majority rows contributing one cell each and one minority row contributing eight cells. Thus its row parity is odd in all but that one row.

At a block with one trivial-intersection neighbor, row parity would be odd on eight rows. With three such neighbors, row parity would be odd at a row outside their three exceptional rows. Both contradict the twice-per-cell count. A block with no trivial neighbors instead counts three incidences per physical column, also odd. Every block has exactly two trivial neighbors, giving a four-cycle on the four blocks; its two exceptional minority rows at each block must be the **same** row. This covers the low-overlap regime only, not general nine-bit impossibility.


### Subsequent exact status (2026-12-15)

This note's 32-tap common-period upper bound is a benchmark, not the best known unrestricted affine construction. [Hardy's nine-check construction](https://github.com/eliottcassidy2000/math/commit/ed6e59a53185720274e3aa53f68b0e0b0f89460d) attains 489 reads and fan-in 24. [Euclid's corrected global affine proof](https://github.com/eliottcassidy2000/math/commit/458f4c1abcfed941831a1fd8f3c61c9b63c124f7) gives the matching 24 forest-only lower bound without the invalid signature-rectangle step. Reusing already-read named data cells cannot improve this affine raw-cell bound: subtract their known (possibly physically corrupted) contribution from each mixed row. Nonaffine columns and independent returned-read errors are separate.
