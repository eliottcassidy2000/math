# The unique repair class for the named 43-read mixed-fault bank

The [43-read mixed bank](https://github.com/eliottcassidy2000/math/blob/8007005782b1727a317f94894f8fe753ac812ed4/research/rule30-43-fixed-reads-one-lie-one-erasure.md) keeps grid residues {0,1,2,4,5,6,8,10,11,12,14} mod 16, omits grid slots 4 and 60, and inserts offset 11107. Modulo the half-period, **11107 is the unique single repair** of those remaining 42 grid reads. This says nothing about other pairs of deletions, other parents, or optimality at 43.

The 20 translated phase pairs that lose distance four are listed below. Every valid repair must separate each of them; by the linked construction 11107 is sufficient. Counting all offsets against just this explicit witness list establishes uniqueness. These are named phase pairs, not difference masks pooled over translation. The different parent keeping {0,1,2,3,4,5,6,7,9,11,13} has its own [negative trade result](https://github.com/eliottcassidy2000/math/blob/25b92b82d6aed3d906ab67a56aae61538d7784ed/research/rule30-44-mixed-bank-no-two-for-one-trade.md).

```js
const C=[[38940,104477],[38941,104476],[23770,89307],[62682,128219],[23771,89306],[62683,128218],[30040,95577],[30041,95576],[29069,94606],[29070,94605],[35218,100755],[35219,100754],[30160,40495],[45577,73480],[40495,30160],[29382,106202],[40666,94918],[7944,111113],[63452,128989],[63453,128988]],N=131072,H=N/2,W=new Uint8Array(N);
let x=1n;
for(let i=0;i<N;i++){
 W[i]=Number(x>>41n&1n); x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);
}
if(!W.every((w,i)=>w!==W[(i+H)&(N-1)]))throw Error('half period');
const P=[0,1,2,4,5,6,8,10,11,12,14];
const base=Array.from({length:64},(_,k)=>k).filter(k=>P.includes(k%16)&&k!==4&&k!==60).map(k=>1024*k);
for(const [i,j] of C)
 if(base.filter(t=>W[(i+t)&(N-1)]!==W[(j+t)&(N-1)]).length!==3)throw Error('invalid witness');
const allowed=[];
for(let t=0;t<H;t++)if(C.every(([i,j])=>W[(i+t)&(N-1)]!==W[(j+t)&(N-1)]))allowed.push(t);
if(JSON.stringify(allowed)!==JSON.stringify([11107]))throw Error('repair inventory');
```
