# Largest-gap supports compress the 68-gap Gilbreath catalog to squares and paths

The full four-gap alphabet {2,6,10,14} has [3,904 extremal admissible words of length 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md), with [five possible spans and six forced start classes](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md). Record only which **gap indices** carry a 14, rather than the **offsets** of the marked primes. The resulting state space is much smaller even though this bit is invisible to the initial half-gap parity (both 14 and the other three gap values have odd half-gap).

| Span | Number of distinct 14 supports | Word multiplicities per support | Gap-14 indices common to all |
|---|---:|---|---|
| 588 or 592, separately | 8 | four 112, four 96 | 21,26,43,48 |
| 596 or 600, separately | 8 | four 112, four 96 | 21,26,43,48 |
| 632 | 6 | four 128, two 32 | 19,24,45,50 |

For 588 and 592 the supports are literally the same. In one orientation the fixed indices are
`2,6,19,21,26,28,36,40,43,48,51,61,65`.
Pick one from {45,46} and independently one from {54,55}. The other orientation is the reflection j→69−j. Supports with 55 (or its reflection) each have 112 word preimages; those with 54 (or its reflection) have 96. The 596 and 600 variants add just the terminal gap-14 index 68 in this orientation and index 1 in the reflection. Their preimage counts do not change.

For 632 one orientation fixes
`1,5,12,14,17,19,24,26,28,33,35,42,45,50,53,58,61`.
The two extra indices can only be (8,56), (7,56), or (7,55), with 128,128,32 preimages, respectively. The fourth corner (8,55) never occurs. Reflection gives the other three supports. Thus the short-span support diagrams are two squares, one per orientation, while the long-span diagrams are two three-vertex paths, before putting back the 2,6,10 labels. Edges here mean relocating a marked 14 across one adjacent position in the support, not asserting a lift of every such edge to any prescribed prime word.

This is a quotient of the [full switch descriptions](https://github.com/eliottcassidy2000/math/blob/94c7865a67aedcd4d0ac80bd856a7926c11162f1/research/weil-gilbreath-cap-seven-68-core-switch-pairs-and-clauses.md). It parallels the [marked tournament block fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md): a binary projection can retain independent switches or leave a forbidden corner, and equal-looking geometric cells need not have equal fiber sizes. These are exact admissible words and unconditional necessary conditions on possible actual runs, not realizations on consecutive primes.

## Replay

The first routine follows the nested-wheel component enumeration of the six-class certificate. The final counts concern gap indices only, not underlying wheel starts.

```js

function lift(BASE,extra,lower){
const M=BASE.reduce((a,b)=>a*b,1),A=new Uint8Array(M);A.fill(1);for(const p of BASE)for(let i=0;i<M;i+=p)A[i]=0;
let last=0,cut;
for(let x=1;x<M;x++)if(A[x]){if(last&&x-last>14){cut=x;break}last=x}
if(!cut)throw Error("missing cut");
const G=[2,6,10,14], log=[],nr=extra.length;let best=lower-1,wit=null,W=new Map;
function go(v,k){
 if(v.length<=best)return;log[k]=(log[k]||0)+1;
 let d=new Uint16Array(v.length), goTo=new Int32Array(v.length).fill(-1), besthere=0, st=-1, I=new Map(v.map((x,i)=>[x,i]));
 for(let i=v.length-1;i>=0;i--){for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&1+d[j]>d[i]){d[i]=1+d[j];goTo[i]=j;}}
  if(d[i]>besthere){besthere=d[i];st=i}}
 if(besthere<=best)return;
 if(k===nr){function read(i,demand,w){
  if(!demand){W.set(w.map((x,i)=>i?x-w[i-1]:0).slice(1).join(),w);return;}
  for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&d[j]>=demand-1)read(j,demand-1,w.concat(v[j]));}}
 for(let i=0;i<v.length;i++)if(d[i]>=lower)read(i,lower,[v[i]]);
 return;}
 const p=extra[k];for(let r=0;r<p;r++)go(v.filter(x=>x%p!==r),k+1);
}
let comp=[];
for(let y=cut;y<M+cut;y++)if(A[y%M]){
 if(comp.length&&y-comp.at(-1)>14){go(comp,0);comp=[];}
 comp.push(y);}
go(comp,0);
return [...W.values()];}

const P=[2,3,5,7,11,13,17,19,23],Q=[29,31,37,41,43,47,53,59,61,67];
const W=lift(P.slice(0,7),P.slice(7),68).filter(w=>Q.every(p=>new Set(w.map(x=>x%p)).size<p));
const groups={};
for(const w of W){
 const s=w.at(-1)-w[0],t=w.slice(1).flatMap((x,i)=>x-w[i]===14?[i+1]:[]),g=groups[s]??={total:0,types:new Set(),counts:{},pos:new Uint32Array(68)};
 g.total++;g.types.add(t.join());g.counts[t.length]=(g.counts[t.length]??0)+1;
 for(const j of t)g.pos[j-1]++;
}
const report=Object.fromEntries(Object.entries(groups).map(([s,g])=>[s,{total:g.total,types:g.types.size,counts:g.counts,always:[...g.pos].flatMap((v,i)=>v===g.total?[i+1]:[]),never:[...g.pos].flatMap((v,i)=>!v?[i+1]:[])}]));

if(W.length!==3904||JSON.stringify(Object.values(report).map(x=>[x.total,x.types]))!=="[[832,8],[832,8],[832,8],[832,8],[576,6]]")throw Error("support census");
console.log(report);
```
