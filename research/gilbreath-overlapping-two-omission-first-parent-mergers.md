# First integer mergers of overlapping two-prime omissions

Start with the actual prime list at 2. Retain 2 and 3, remove exactly two later primes in each of two tapes, and require the two deletion sets to have intersection of size one. Name two successive **original** primes (p,q) strictly after all omissions. Compare the entire right edges of the absolute-difference triangle of **half-gaps among odd primes**, at both named endpoints. Require an earlier common endpoint to have different counts of hot edge cells (value ≥2). This distinguishes a genuine difference of integer heat histories, not just a difference of deletion names.

| Allowed deletion sets | Keep every leading one through q? | Earliest p,q | Two deletion sets | Earlier common endpoint and hot counts |
|---|---|---|---|---|
| Arbitrary pairs | Not required | 23, 29 | {5,13}, {5,17} | 19: 1 vs 2 |
| Arbitrary pairs | Yes | 31, 37 | {13,29}, {17,29} | 19: 1 vs 2 |
| Each pair is adjacent in the original list | Not required | 71, 73 | {23,29}, {29,31} | 37: 7 vs 8; apices 1 vs 3 |
| Each pair is adjacent in the original list | Yes | 103, 107 | {71,73}, {73,79} | 83: 2 vs 4; both apices 0 |

In the last line the two edges at 83 start with (2,4,1,0,1,0) and (6,4,3,2,1,0); the remaining coordinates agree. At 103 their common edge is `11101100010100001010111`; at 107 it is `210110111100111110011010`. Digits here each name a single edge entry. The whole normalized edge at 103 is already binary; the nonbinary entry at 107 arises in a fresh shallow position.

For the alternative named-parent convention, take the previous apex and the new edge's penultimate entry. Require the immediately preceding original prime to have been retained in both tapes and both named parent values to agree at p. The previous-apex test is the only extra numerical test after matching the full current edge. The four earliest first checkpoints are now **23, 71, 37, 103**, respectively for unrestricted, adjacent, cold unrestricted, and cold adjacent pairs. The cold unrestricted check shifts from 31 to 37 because 29 was omitted. At 103 the actual named parents for both tapes are (0,1), even though the integer edges at 101 are distinct (three hot entries vs two). See the separate [parent-alias audit](https://github.com/eliottcassidy2000/math/blob/eec05ccae72011758c5d9f44e4b5675c099face4/research/weil-gilbreath-overlapping-omissions-parent-alias-before-merger.md) for contiguous blocks of arbitrary length, with heat measured at apices instead of inside edges.

## What a merger remembers

For old edge a=(a₀,a₁,…), a common append g sets b₀=g and bᵢ₊₁=|bᵢ−aᵢ|. Thus equality at p forces equality at q and forever on any common continuation. The second checkpoint is a reproducibility check, not an independent restriction. Conversely this state does not remember past heat or even whether the leading-one property previously failed: the first adjacent example has a 1 versus 3 normalized apex at 37.

For the protected cases the normalized apex at every retained endpoint is 0 or 1. This exactly guarantees preservation of the original leading ones: the first unnormalized difference is 1, and at the following steps its even neighbor is twice the corresponding normalized half-gap apex. The leading update is |1−2z| and stays 1 iff z∈{0,1}.

## Exact replay and minimality

Enumerate every two-omission set ending before p, group by the integer edge at p, and compare only sets with one common omission. Test heat at common endpoints and the actual next original prime. Trial division through 107 and the recurrence suffice; no assertion about all omission masks or all actual prime prefixes is being made. This extends the [single-omission merger](./gilbreath-thirteen-single-omission-edges-merge-exactly.md) with genuine overlapped supports.

```js

function ok(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2}
const p=Array.from({length:108},(_,i)=>i).filter(ok);
function T(S,t){
 let q=3,e=[],h=new Map(),cold=true;
 for(let j=2;j<=t;j++)if(!S.includes(j)){
  const b=[(p[j]-q)/2];for(const a of e)b.push(Math.abs(a-b.at(-1)));
  e=b;q=p[j];const z=e.at(-1);cold&&=z<=1;
  h.set(q,[z,e.filter(x=>x>=2).length,e.join(",")]);
 }
 return {e:e.join(","),h,cold};
}
let first={};
function record(k,P,t,D){first[k]??=[p[t],p[t+1],...P.map(s=>s.map(i=>p[i])),D]}
for(let t=5;t<p.length-1;t++){
 const M=new Map();
 for(let i=2;i<t;i++)for(let j=i+1;j<t;j++){
  const S=[i,j],x=T(S,t),parent=p[t];
  for(const [U,y] of M.get(x.e)??[]){
   if(S.filter(i=>U.includes(i)).length!==1)continue;
   const diff=[...x.h].filter(([q,v])=>q<parent&&y.h.has(q)&&v[1]!==y.h.get(q)[1]);
   if(!diff.length)continue;
   const D=diff.map(([q,v])=>[q,v,y.h.get(q)]);
   const both=T(S,t+1).cold&&T(U,t+1).cold;
   const adj=j===i+1&&U[1]===U[0]+1;
   record("all",[S,U],t,D);
   const prev=p[t-1];
   if(x.h.has(prev)&&y.h.has(prev)&&x.h.get(prev)[0]===y.h.get(prev)[0]){
    record("parent",[S,U],t,D);if(adj)record("adjParent",[S,U],t,D);
    if(both)record("coldParent",[S,U],t,D);if(adj&&both)record("adjColdParent",[S,U],t,D);
   }
   if(adj)record("adj",[S,U],t,D);
   if(both)record("cold",[S,U],t,D);
   if(adj&&both)record("adjCold",[S,U],t,D);
  }
  if(!M.has(x.e))M.set(x.e,[]);
  M.get(x.e).push([S,x]);
 }
}
const target={all:23,adj:71,cold:31,adjCold:103,parent:23,adjParent:71,coldParent:37,adjColdParent:103};
for(const [k,v] of Object.entries(target))if(first[k]?.[0]!==v)throw Error(k);
for(const k in target)console.log(k,JSON.stringify(first[k]));

```
