# Three fixed XOR reports are sharp for the seven-erasure frontier

Retain the [trusted span and full wheel through seven erasures](https://github.com/eliottcassidy2000/math/blob/d97b0d5194cbcc6db090e7412e99c22fe0123ddd/research/erdos-gilbreath-seven-erasure-prefix-repair-budgets.md). The reference tapes differ at only one position (offset 78 versus 82). At each position define a raw bit to be 1 iff the offset differs from **both** references there; use fixed linear XOR reports of those bits. This is a pooled-report model. Reports are exact, and there are no wrong answers in the remaining row or in the checks. It extends the [pooled parity read](https://github.com/eliottcassidy2000/math/blob/5ee96b2e4e098ff84453e8b9f6527b60cb33d4d3/research/erdos-gilbreath-two-fixed-pooled-parity-reads.md) from errors to erasures, with a different obstruction.

| Max erasures |0|1|2|3|4|5|6|7|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fixed extra XOR reports |0|0|1|2|2|3|3|3|
| known erasure pattern, worst-case extra XOR reports |0|0|1|2|2|3|3|3|
| prior fixed raw offset reads |0|0|3|3|4|6|6|6|

A fixed bank using the reference-offset names 46,60,100,166,186,282 works through seven erasures. XOR the bits at (46,166,186,282), XOR those at (60), and XOR those at (100,282). The bank uses six physical positions (still optimal as a fixed support) but returns only three bits. Normally the reference's answer is 000.

## Why the lower bounds survive pooling

For fixed reports, every rival that differs in at most k third-row entries can mimic the reference row by erasing those differences. For a known pattern E, only rivals with row mismatch support contained in E need be considered. All reference raw bit vectors are zero. Thus a legal linear bank must avoid annihilating every rival support vector in the respective test.

With E={8,12,16}, the raw support vectors include the full nonzero part of the two-dimensional space spanned by {12} and {16,17,18}, where sets here are zero-based position indices. With E={8,12,16,41,42}, they include the full nonzero part of the three-dimensional space spanned by those two and {45}. A linear map of rank below the subspace dimension has a nonzero kernel there, so fewer reports cannot work. This also proves the known-pattern lower bound even if noiseless reports are selected adaptively: the all-zero transcript fixes the linear forms seen along its accepting path. For two erasures at least one report is needed, e.g. erase {8,12}. The fixed upper banks below therefore establish both budget rows without finding any erasure-specific bank.

## Replay against the 77-tape census

Use the linked source's standalone code through the construction of R (each row [e,k,p] stores mismatch mask, mismatch count, and position tape; O and T are the two references). Reuse its helper functions bit and pop. The code below then verifies the fixed banks and the lower-bound subspaces.

```js
const raw=R.filter(([e])=>e).map(([e,k,p])=>({e,k,b:p.reduce(
 (z,v,i)=>v===O[i]||v===T[i]?z:z|bit(i),0n)}));
const bank=[10,12,18,26,30,45];
const masks=[[],[],[38],[2,36],[6,42],[57,2,36],[57,2,36],[57,2,36]];
for(let k=0;k<=7;k++)for(const x of raw.filter(x=>x.k<=k)){
 const a=bank.reduce((s,i,j)=>s|((x.b&bit(i))?1<<j:0),0);
 if(!masks[k].some(y=>pop(BigInt(a&y))%2))throw Error([k,a]);
}
for(const [E, supports] of [
 [[8,12,16],[[12],[16,17,18]]],
 [[8,12,16,41,42],[[12],[16,17,18],[45]]]
]){
 const e=E.reduce((x,i)=>x|bit(i),0n),
       basis=supports.map(S=>S.reduce((x,i)=>x|bit(i),0n));
 for(let a=1;a<1<<basis.length;a++){
  const b=basis.reduce((x,v,i)=>a>>i&1?x^v:x,0n);
  if(!raw.some(r=>r.b===b&&(r.e&e)===r.e))throw Error([E,a]);
 }
}
```

This is an exact distinction between the number of physical addresses and the number of reported pooled bits. It does not turn any admissible tape into a consecutive-prime witness.
