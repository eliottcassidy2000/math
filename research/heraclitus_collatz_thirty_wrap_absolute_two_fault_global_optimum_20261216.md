# The 30-wrap absolute Collatz code needs 24 cells, even with no pinned prefix

Use the exact ten-table board of [Euler's 30-wrap absolute bank](https://github.com/eliottcassidy2000/math/blob/2394ab2787888c2702496c396048a9c1676dd823/research/collatz-30-wrap-absolute-hybrid-code.md). A product cell supplies a ten-bit flip-support mask. The code reads its dot product with a ten-bit input (so this is the **parity-incidence superposition**, not a single hidden-table or single-orbit model). The [24 factored-cell construction](https://github.com/eliottcassidy2000/math/blob/f5403bb3cb622db1ef1919bf926405bc1b3b39a8/research/collatz-30-wrap-absolute-two-fault-pinned-augmentation.md) already corrects two wrong replies, but previously the optimum required keeping its 15-cell prefix. The same total is optimal among **all movable fixed banks**, even in a relaxation permitting arbitrarily many physical copies of every mask.

## A small integral dual certificate

Each of the following 18 nonzero input differences carries an integer weight. Every available read distinguishes input differences of total weight at most 8. In particular the inequality holds for each copy of a repeated mask. The weights sum to 37. A bank correcting two errors must distinguish every nonzero difference at least five times. Summing these demands at the weights below gives (8nge5cdot37=185), so (nge24). No dimension bound or assumption that masks are distinct is needed. More generally the same witness gives (ngelceil37(2e+1)/8ceil) for (e) errors on this board.

The exact ten-order support sweep and the certificate fit in this replay. The sweep includes *all integer products* in the union of the active strips, even products that do not factor in the allowed square. This is a harmless relaxation for the lower bound. A product outside the strips has support zero and contributes nothing.

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const D=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const A=new Set();
for(const n of m)for(let j=1;j<=30;j++)for(let p=j*n;p<j*(n+12)&&p<31*m[0];p++){
  A.add(m.reduce((s,z,i)=>s|((((p%z)^(p%(z+12)))&1)<<i),0));
}
if(A.size!==30||D.reduce((s,[v,w])=>s+w,0)!==37)throw Error('certificate');
for(const a of A)if(D.reduce((s,[v,w])=>s+w*par(v&a),0)>8)throw Error(a);
```

The upper bound needs no new product search: the cited pinned bank already has 24 distinct literal cells in one radius-22,297 square. Finally, at each of sites 2, 5 and 7 (zero-based), exactly four distinct available masks hit its singleton difference. Therefore **every** design correcting two errors must repeat at least one incident mask at each of those three sites, because each needs five hits. This last statement is about distinct physical products with equal masks, not rereading a corrupted report.

This resolves the movable fixed-budget question on the specified board, not across arbitrary boards, adaptive schemes, or a different raw single-hidden-order decoder.
