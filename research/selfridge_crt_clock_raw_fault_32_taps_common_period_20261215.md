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
