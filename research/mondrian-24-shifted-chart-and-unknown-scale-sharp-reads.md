# Reading which shifted Mondrian chart you are in

The [exact contact-cutoff calculation](https://github.com/eliottcassidy2000/math/blob/ad519f26447479f9851df3d6a739f52a17c0cbf5/research/mondrian-24-authentic-residue-exact-contact-cutoff-2688.md) leaves four positive shifted charts if the extra pair-adjacency requirements are not enforced. The [nearby local read spectrum](https://github.com/eliottcassidy2000/math/blob/1de1b0a978ddd71f618ba90fd7873a8f902baf73/research/mondrian-24-seam-flip-local-read-spectrum.md) then works *inside* a chosen chart. Here we solve a different read problem: identify **which** of those four charts, or the original chart, we have, and recover the shift d if present. Allow every integer d from 2688 to 4199, not just a preannounced d.

The sharp fixed counts (clean / one flagged erasure / one arbitrary wrong report) are **4 / 5 / 9**. The sharp adaptive counts are **3 / 4 / 7**. For a clean fixed bank use {2,4,6,8}; add tile 9 for one erasure. For one wrong fixed use {2,3,4,5,6,7,8,9,11}. Reports are exact side pairs, with distinct physical tile labels. All heights agree: no joint-axis sharing is available when deciding the chart itself. The figures do not price perturbations within any of the five diagrams.

## Why three sample shifts give an all-shift proof

Write k=0 for the unchanged chart and k=1,..,4 for the length of the suffix of (2048,3456,5040,6888) moved. Subtract each original width. The nonconstant tile reports are 0 or ±d, with sign fixed by the tile; their five patterns are the columns in the replay. The labels 9,11,13 have the same column but are distinct reads. Every constant report can be omitted: it is always possible for it to agree, conveying no information, even when there is a potential lie.

Any two different amplitudes at the same k differ exactly on the nonzero entries. For different k, moving from equal to unequal amplitudes can only separate more entries, not fewer. Thus the fixed distances need just a finite symbolic test. For feedback with at most one lie, at most two distinct nonzero valid magnitudes ever occur on a legal transcript. At one observed magnitude the unseen magnitudes remain symmetric, and at least two sample unseen options remain if there are three total; the finite decision tree cannot prematurely name an unseen magnitude. After two different magnitudes have appeared, an unseen magnitude cannot remain feasible, since two reports would have to be wrong. Thus the three-symbol decision tree lifts to any amplitude set of size at least three, lazily naming new magnitudes. A wrong report not among a particular tile’s possible genuine symbols is always the same invalid-response branch. The lower bound is supplied by the three-symbol subfamily. Erasure replay makes one extra adversarial branch and never adds an amplitude.

The minimax recursion keeps (unread labels, zero-fault candidates, one-fault candidates, erasure available). A new answer keeps matching candidates on their old layer and moves every previously clean mismatch to the spent layer if lies are enabled. One available erasure leaves the candidates unchanged and consumes that label. Take the minimum over next labels of the worst remaining legal branch. This tests all adaptive strategies in the stated model.

## Exact replay

```js
console.log((()=>{
const U=[["0,0,0,0,1",[2]],["0,0,0,0,-1",[3]],["0,0,0,1,0",[4]],["0,0,0,-1,-1",[5]],["0,0,1,0,0",[6]],["0,0,-1,-1,-1",[7]],["0,1,0,0,0",[8]],["0,-1,-1,-1,-1",[9,11,13]]];
const probes=U.flatMap(([f,lab])=>lab.map(j=>[j,f.split(",").map(Number)]));
function pop(n){let c=0;for(;n;n&=n-1)c++;return c;}
function solve(N,errors,erasures){
 const worlds=[[0,0]];for(let k=1;k<=4;k++)for(let d=1;d<=N;d++)worlds.push([k,d]);
 const T=probes.map(([j,row])=>worlds.map(([s,d])=>s?row[s]*d:0)), K=T.length,R=(1<<K)-1, Z=(1<<worlds.length)-1;
 const dist=[];for(let i=0;i<worlds.length;i++)for(let j=0;j<i;j++)dist.push(T.reduce((a,u,k)=>a|(+ (u[i]!==u[j])<<k),0));
 function fixed(d){for(let k=0;k<=K;k++)for(let m=0;m<=R;m++)if(pop(m)===k&&dist.every(x=>pop(x&m)>=d))return [k,probes.filter((_,j)=>m>>j&1).map(x=>x[0])];return null;}
 const reports=T.map(row=>{let S=new Map();row.forEach((r,k)=>S.set(r,(S.get(r)||0)|(1<<k)));return [...S.values()];});
 const memo=new Map();
 function f(u,a,b,e){
   if(pop(a|b)<=1)return 0;
   let key=u+","+a+","+b+","+e;if(memo.has(key))return memo.get(key);
   let best=100;
   for(let j=0;j<K;j++)if(u>>j&1){
    const v=u^(1<<j);let worst=0;
    for(const S of [...reports[j],0]){
     let A=a&S,B=(b&S)|(errors?(a&~S):0);
     if(A|B)worst=Math.max(worst,f(v,A,B,e));if(worst+1>=best)break;
    }
    if(e&&worst+1<best)worst=Math.max(worst,f(v,a,b,0));
    best=Math.min(best,1+worst);
   }
   memo.set(key,best);return best;
 }
 return [fixed(1),fixed(2),fixed(3),f(R,Z,0,erasures),memo.size];
}
return [1,3].map(N=>[N, ...[[0,0],[0,1],[1,0]].map(([e,f])=>solve(N,e,f))]);
})());
```
