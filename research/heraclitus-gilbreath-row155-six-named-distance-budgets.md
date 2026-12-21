# Six named distance budgets at the top of the repetition-free row-155 bank

Extend [Lagrange's uniform top-distance budgets](https://github.com/eliottcassidy2000/math/blob/64729044c9a72fcc5b102ff45a5a4ec59c3ebb3e/research/lagrange-gilbreath-row155-simple-balanced-top-99-distances.md) to different required distances on the six weakest named pairs. The source language is the same twenty folded words; only distinct balanced physical XORs are allowed. Let the six weak pairs be (8,6),(8,18),(8,19),(0,10),(0,13),(0,14), in zero-based word labels. Require distance ≥3030−s_i on weak pair i and distance ≥3030 on all other pairs. For nonnegative integral allowances s_i let S=Σs_i, Q=max s_i, and N=min(floor(S/2),S−Q). If N≤45, the minimum number of reads is exactly
```
5982 − N.
```
In particular, granting a larger allowance to just one weak pair does not save any read. Granting one unit each to two distinct weak pairs saves one, regardless of which two.

## Proof

Among all 6004 balanced masks, exactly 22 separate none of the six weak pairs. A mask's six separation bits have even XOR (the six source difference vectors sum to zero). Hence any other deleted mask consumes at least two allowances, giving floor(S/2), and consumes at least one allowance outside any single named pair, giving S−Q. These bounds apply whether or not the 22 free deletions are used.

For the converse, first delete those 22. The six allowances define six shores of stubs; join stubs of distinct shores. There is a matching of N pairs in the complete multipartite graph on the stubs: if Q≥ceil(S/2), pair every stub outside the largest shore with one in it; otherwise pair stubs from the two currently largest shores until at most one remains. The second procedure preserves the condition that the largest shore is at most the ceiling of half the number of remaining stubs, by decreasing the two largest counts when necessary.

Each unordered pair of weak-pair indices has at least 127 distinct masks separating exactly those two and no other weak pair. Thus each matched stub pair can be assigned a different such mask, since N≤45. The least initial distance on any nonweak pair is 3097. The 22+N deletions lose at most 67 there, so all nonweak targets remain valid. No optimization of the other 184 distances is needed in this region.

This is a named-budget transfer to a matching, not the previous scalar equal-distance periodic problem. It is exact for the supplied finite folded language and does not settle Gilbreath or uniform-bank packing.

## Exact census replay

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const W=[[8,6],[8,18],[8,19],[0,10],[0,13],[0,14]];
function bit(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
const B=Array.from({length:1<<15},(_,m)=>m).filter(m=>C.reduce((a,x)=>a+bit(m&x),0)===10);
const h=Array(64).fill(0);
for(const m of B)h[W.reduce((s,[i,j],k)=>s|(bit(m&(C[i]^C[j]))<<k),0)]++;
if(B.length!==6004||h[0]!==22||W.reduce((s,[i,j])=>s^C[i]^C[j],0)!==0)throw Error('inventory');
for(let i=0;i<6;i++)for(let j=0;j<i;j++)
 if(h[(1<<i)|(1<<j)]<127)throw Error('two-label capacity');
let rest=Infinity;
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
 const v=B.reduce((s,m)=>s+bit(m&(C[i]^C[j])),0);
 if(W.some(([a,b])=>i===a&&j===b||i===b&&j===a)){if(v!==3030)throw Error('weak distance');}
 else rest=Math.min(rest,v);
}
if(rest!==3097)throw Error('headroom');
```
