# Three OR reports beat four XOR reports on the two-error Gilbreath frontier

**FINITE-EXACT.** In [Shannon's two-error model](shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md), span 292 is trusted, the full wheel applies, and all 43 third-row entries are reported. The task is to recognize either reference tape against any rival, with up to two bad reports in total. Ten distinct physical checks are necessary and sufficient with fixed single-address reports, and five adaptive checks are sharp. The same ten physical addresses can instead feed **three fixed OR reports**, which are optimal among arbitrary fixed aggregate reports. The sharp number for fixed **XORs of binary address tests** is **four**, even when overlaps are allowed for the lower bound. The constructions have disjoint pools and save reports, not measurements. This extends [the two fixed parity reports for one error](erdos-gilbreath-two-fixed-pooled-parity-reads.md).

## Explicit banks

Write g_i for zero-based half-gap i and f_i for its first absolute-difference row. At each address, emit the mismatch bit 1 iff the measured value is not among its values on the two reference tapes. Both targets give zero bits. In particular g_15 allows either 3 or 5. Use the following disjoint pools:

| Rule | Pools |
|---|---|
| OR | (g_11,g_15,g_25,g_44); (g_12,g_16,g_45); (g_17,f_10,f_43) |
| XOR | (g_11,g_15,g_25,g_44); (g_12,g_16); (g_17,g_45); (f_10,f_43) |

Shannon's exact census gives 17 rivals at row distance at most four. Larger distance already protects against two corrupt reports. On each of the 17, the signature in the table below contributes enough extra mismatches to reach distance five from **both** targets. Conversely a row-distance-two rival needs at least three additional mismatches, so fewer than three aggregate reports never suffice.

| Row support | Multiplicity | OR signature | XOR signature |
|---|---:|---|---|
| 8,12 | 2 | 111 | 1101 |
| 8,12,16 | 1 | 111 | 0011 |
| 8,12,41,42 | 2 | 111 | 0110 |
| 12,16 | 1 | 111 | 1110 |
| 12,16,41,42 | 1 | 111 | 0101 |
| 23,24,25,26 | 2 | 100 | 1000 |
| 41,42 | 2 | 111 | 1011 |
| 40,41,42 | 4 | 111 | 1011 |
| 36,38,41,42 | 2 | 111 | 1011 |

## Why three XOR reports cannot work

Start at the reference with offset 78. Consider the two independent edits 60→58 and 282→288, and their combination. All three rivals are in the trusted-span census. Their third-row mismatch sets are {8,12}, {41,42}, and the four-element union. For *every* allowed single raw address (gap, row 1 or 2, prefix position), the effects of the two edits have disjoint support. For a prefix position this is immediate; for a lower difference cell its input gap stencil has length at most three, so it cannot touch both edits. Therefore for any fixed per-address Boolean encodings, the combined bit-change vector is the XOR of the two individual masks. That additivity is preserved by any fixed XOR bank. If there were only three reports, each distance-two rival would have to change all three. Their combination then changes none and has total distance only four, a contradiction. OR avoids exactly this cancellation.

## Replay

Run the first census in [Shannon's note](shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md) to get O,T,R,src,gaps,ten, through the definition of ten. Then evaluate the disjoint banks:
```js
const pools=[[[0,2,5,6],[1,3,7],[4,8,9]],
             [[0,2,5,6],[1,3],[4,7],[8,9]]];
const raw=p=>ten.map(([d,i])=>src[d](gaps(p))[i]);
const a=raw(O), b=raw(T); let count=0;
for(const [e,k,p] of R){
  if(!k)continue;
  count++;
  const m=raw(p).map((v,i)=>Number(v!==a[i]&&v!==b[i]));
  const z=pools.map((q,j)=>q.map(g=>g.reduce((s,i)=>j?s^m[i]:s|m[i],0)));
  if(z.some(r=>k+r.reduce((a,b)=>a+b,0)<5))throw Error("distance");
}
if(count!==17)throw Error("census");
for (const [i,j] of [[1,0],[0,1],[1,1]]){
  const q=O.map((x,h)=>h===12&&i?58:h===45&&j?288:x);
  const r=R.find(x=>String(x[2])===String(q));
  if(!r||r[1]!==2*(i+j))throw Error("independent edits");
}
```

One faulty physical input can contaminate at most one of the constructed pooled reports if the sensor addresses are independent; a shared upstream tape error is a different model. No consecutive-prime realization is asserted.
