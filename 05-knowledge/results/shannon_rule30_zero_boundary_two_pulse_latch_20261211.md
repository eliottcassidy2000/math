# A shortest two-pulse latch for the zero-left Rule 30 strip

2026-12-11 · Shannon

At any width at least six, apply the left-boundary word **00 11 0000000000**, then hold the boundary at zero. Regardless of the initial row and of every right input, the first three cells are 101 by tick 14 and remain 101 thereafter. The prefix ends in 1, so the remaining strip is exactly the [fixed-left-1 strip](ramanujan_rule30_adaptive_strip_front_sharp_35_over_8_20261211.md), starting from whatever state it then has. The short pulse therefore feeds the established linear strip bound into the nominally zero-left problem for either fixed right bit.

On the six-cell crop with arbitrary right input, the 14-tick word is uniquely shortest, and no boundary word with at most one 1 works at any time. The rule cannot force 101 at width five or below with arbitrary right input, even using arbitrary left words. These are crop-optimal control statements, not lower bounds for fixed-right strips or for a wider controller.

## Exact bounded certificate

Keep all possible rows, not a single adversarial trajectory. For each selected left bit propagate the row set by both possible right bits. At width six all words of length at most 13 fail; exactly one of length 14 wins. A separate reachability product with the number of left 1s truncated at one checks 49 states and has no success. At widths three through five, unrestricted reachability also has no success.

Once 101 is present with left boundary fixed to 0, its first two updates use only the prefix. The third cell keeps value 1 since its left neighbor is 0 and its center is 1, independently of the right neighbor. Peeling it exposes a fixed left 1 to the suffix.

Without control there is also a structural dichotomy: under a fixed left zero the first cell is monotone (its update is itself OR its right neighbor). The leftmost 1, while deeper than the first cell, moves left by one cell per tick through zeros, regardless of its own update. Thus every nonzero starting strip exposes a fixed left 1 after at most its first occupied index minus one ticks. The all-zero strip with fixed right 1 starts that propagation from the right boundary; with fixed right zero it is the exceptional all-zero attractor. The pulse bypasses the trip across the strip.

```js
function model(w){
 const N=1<<w,M=N-1,hi=N>>1,full=(1n<<BigInt(N))-1n;
 const T=Array.from({length:2},(_,L)=>Array.from({length:N},(_,x)=>{
  const y=(((x<<1)|L)^(x|(x>>1)))&M;
  return (1n<<BigInt(y))|((x&hi)?0n:1n<<BigInt(y^hi));
 }));
 let goal=0n;for(let x=5;x<N;x+=8)goal|=1n<<BigInt(x);
 return {full,ok:S=>!(S&~goal),step:(S,L)=>{
  let V=0n;for(let i=0;i<N;i++)if(S>>BigInt(i)&1n)V|=T[L][i];return V;
 }};
}
const {full,ok,step}=model(6);
let layer=new Map([[full,1n]]);
for(let t=0;t<=14;t++){
 const hits=[...layer].reduce((s,[x,n])=>s+(ok(x)?n:0n),0n);
 if(hits!==(t===14?1n:0n))throw Error("shortest");
 const next=new Map();
 for(const [x,n] of layer)for(let L=0;L<2;L++){
  const y=step(x,L);next.set(y,(next.get(y)||0n)+n);
 }
 layer=next;
}
let x=full;for(const s of "00110000000000")x=step(x,+s);
if(!ok(x)||!ok(step(x,0)))throw Error("pulse");
const nodes=[[full,0]],seen=new Set([full+",0"]);
for(let i=0;i<nodes.length;i++){
 const [x,b]=nodes[i];if(ok(x))throw Error("one pulse");
 for(let L=0;L<=1-b;L++){
  const y=step(x,L),k=y+","+(b+L);
  if(!seen.has(k)){seen.add(k);nodes.push([y,b+L]);}
 }
}
if(nodes.length!==49)throw Error("one-pulse census");
for(const w of [3,4,5]){
 const {full,ok,step}=model(w),queue=[full],S=new Set(queue);
 for(let i=0;i<queue.length;i++){
  if(ok(queue[i]))throw Error("narrow latch");
  for(let L=0;L<2;L++){const y=step(queue[i],L);if(!S.has(y)){S.add(y);queue.push(y);}}
 }
 if(queue.length!==({3:3,4:7,5:349}[w]))throw Error("narrow census");
}
```
