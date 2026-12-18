# The fixed 41-read Rule 30 bank cannot be shortened by a two-to-one exchange

At pivot −41 and 131,072 possible phases, the [published 41-read bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) corrects one wrong report. Its 436 pairs at distance three already rule out **every** way to delete two reads and add one new offset, even allowing all half-period classes. This is a local search obstruction, not a lower bound of 41 for other banks.

There are 820 pairs of deleted positions. For 441 of them, a distance-three phase pair differs at both deleted positions, leaving distance one and requiring at least two replacements. For the remaining 379, each old distance-three pair differing at exactly one deleted position must be separated by the new probe. There are 26–98 such named pairs per deletion. Testing all 65,536 half-period classes yields **no** replacement for any of the 379. No old distance-four pairs are needed for the obstruction.

A one-position deletion alone is also impossible: the pair-of-deletions test would then admit restoring the second removed position. In the replay existing classes are excluded as new candidates; reusing an already kept class is not an allowed new read, and restoring either deleted class still fails by the original check that every column hits a tight pair (also checkable directly from the census below). The antipodal complement relation allows reducing every offset to its class: complementing a fixed column never changes pairwise Hamming distance.

Exact replay (JS, no external data). Four disjoint chunks guarantee that a pair at distance three agrees on at least one chunk. Count each pair only in the first chunk on which it agrees.

```js
const answer = (() => {
const reads=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const L=1<<17,H=L/2, W=new Uint8Array(L), cap=(1n<<42n)-1n;
let x=1n;for(let i=0;i<L;i++){W[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&cap;}
const A=new Uint32Array(L),B=new Uint32Array(L);
for(let j=0;j<41;j++){const T=j<32?A:B;for(let i=0;i<L;i++)if(W[(i+reads[j])&(L-1)])T[i]|=1<<(j%32);}
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const crit=[];
for(let c=0;c<4;c++){
 const l=(41*c/4)|0,r=(41*(c+1)/4)|0, head=new Int32Array(1<<(r-l)),next=new Int32Array(L);head.fill(-1);
 for(let i=0;i<L;i++){
  let key=0;for(let j=l;j<r;j++)key=2*key+((j<32?A[i]:B[i])>>>(j%32)&1);
  for(let k=head[key];k>=0;k=next[k]){
   const a=(A[i]^A[k])>>>0,b=(B[i]^B[k])>>>0;
   if(pop(a)+pop(b)!==3)continue;
   let old=false;
   for(let f=0;f<c;f++){const lo=(41*f/4)|0,hi=(41*(f+1)/4)|0;let nz=false;for(let j=lo;j<hi;j++)if(((j<32?a:b)>>>(j%32)&1)){nz=true;break}if(!nz){old=true;break}}
   if(!old)crit.push([i,k,a,b]);
  }
  next[i]=head[key];head[key]=i;
 }
}
let impossible=0,after3=0, surviving=[],jointCounts=new Array(41).fill(0).map(()=>new Array(41).fill(0)), hist={};
for(let j=0;j<41;j++)for(let k=j+1;k<41;k++){
 const need=[];let forced=false;
 for(const [i,l,a,b] of crit){const s=((j<32?a:b)>>>(j%32)&1)+((k<32?a:b)>>>(k%32)&1);if(s===2){forced=true;break}if(s===1)need.push([i,l]);}
 if(forced){impossible++;continue;}
 const C=[];const existing=new Set(reads.map(v=>v%H));
 outer:for(let t=0;t<H;t++){if(existing.has(t))continue;for(const [i,l] of need)if(W[(i+t)&(L-1)]===W[(l+t)&(L-1)])continue outer; C.push(t)}
 if(C.length)surviving.push([j,k,need.length,C]);
 jointCounts[j][k]=need.length;hist[need.length]=(hist[need.length]??0)+1;after3++;
}
return {crit:crit.length,impossible,after3,surviving,hist};
})();
if (answer.crit !== 436 || answer.impossible !== 441 || answer.after3 !== 379 || answer.surviving.length) throw Error("unexpected census");
console.log(answer);
```

The calculation is about noisy phase identification in one finite Rule 30 pivot, not the Rule 30 center-column conjecture. To improve this bank by local replacement one must change more than a two-to-one exchange, or take a route through a different viable bank first.
