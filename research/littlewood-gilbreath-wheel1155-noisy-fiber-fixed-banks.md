# Noisy coordinate recovery in the 509,607,936-tape Gilbreath fiber

**Finite-exact.** Start with the [fixed length-173 raw observation fiber and its 22 Cartesian factors](https://github.com/eliottcassidy2000/math/blob/23e766edffbaa91147312dea73e15f271acbd7d9/research/erdos-gilbreath-wheel1155-fiber-read-budget-and-free-root.md). Read either a named retained point or a named half-gap. Each coordinate is physical, so repeated readings of the same coordinate are not allowed. In the mixed model a named point and a named gap are distinct slots even if their numerical values in a block encode the same local choice. The bank is chosen in advance. A wrong read can replace one answer by an arbitrary value, and the decoder is not told its position.

| Available reads | One known erasure: minimum | Number of minimum banks | One unknown wrong value: minimum | Number of minimum banks |
|---|---:|---:|---:|---:|
| Half-gaps only | 56 | 7,776 | Impossible | 0 |
| Retained points only | Impossible | 0 | Impossible | 0 |
| Both | 56 | 29,158,815,684,096,000 | **87** | **9,800,000** |

Both impossibilities persist even if all coordinates of the respective kind are read. In the binary block `354/534`, the point traces disagree at exactly one slot, the gap traces at exactly two. Together this is the elementary three-coordinate certificate, versus one for a point or two for gaps. For the mixed model no bank tolerates two arbitrary wrong values: the same pair differs in only three slots, even on the full bank.

## Proof

A fixed bank handles one erased response iff its report vectors have Hamming distance at least two. It corrects one unknown wrong response iff they have distance at least three: balls of radius one around distinct report vectors are disjoint exactly at that distance. The proof works for each coordinate's own nonbinary response alphabet.

In this fiber each query depends on exactly one factor or is constant, since the cumulative span at every common cut is fixed. Therefore any acceptable bank must have the asserted distance in every local factor by comparing tapes which differ only in that factor. Conversely those local distances suffice since every pair differs in at least one factor. Minimum bank sizes add and numbers of minimum banks multiply, without requiring all pairwise distances within a factor to be equal.

The one-error mixed census decomposes as eleven binary factors of cost three with a unique minimum bank, two binary factors of cost three with 35 minimum banks each, three ternary factors of cost six with 20 minimum banks each, and six remaining factors (two ternary and four quaternary) of cost five with a unique minimum bank each. This gives `13*3 + 3*6 + 6*5 = 87` and `35^2 * 20^3 = 9,800,000`.

This is fixed-bank recovery, not an adaptive noisy bound or a claim about actual consecutive primes.

## Exact replay

The full local factor sequence is copied from the pinned reconstruction. For each possible coordinate store the pairs it distinguishes. Require each pair to be covered at least two or three times. All uninformative coordinates are discarded since they cannot occur in a minimum bank.
```js
const W0=[["3435154515424","3435334533424","3453334533424"],["3534","5334"],["354","534"],["35154335424","35334515424","53334515424"],["3354","3534","5334"],["32454","54234"],["354","534"],["3534","5334"],["335424","353424","515424","533424"],["33534","35334","51534","53334"],["354","534"],["335424","353424","515424","533424"],["33534","35334","51534","53334"],["354","534"],["354","534"],["32454","54234"],["3354","3534","5334"],["15433354","15433534","33451534"],["35334","53334"],["3534","5334"],["33534","51534"],["354","534"]];
const report=(()=>{
function solve(W,mode,d){
 let A=W.map(s=>{let z=0;const g=[...s].map(Number),p=g.map(x=>z+=x);return mode==="gap"?g:mode==="point"?p:g.concat(p);});
 let pairs=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)pairs.push([i,j]);
 const M=[];for(let j=0;j<A[0].length;j++){const k=pairs.reduce((a,[x,y],i)=>a|((A[x][j]!==A[y][j])<<i),0);if(k)M.push([j,k]);}
 const max=pairs.map((_,i)=>M.filter(([j,k])=>k>>i&1).length);if(Math.min(...max)<d)return null;
 let b=Infinity,c=0;
 function dfs(j,S,k){if(k>b)return;if(S.every(x=>x>=d)){if(k<b){b=k;c=0;}c++;return;}if(j===M.length)return;dfs(j+1,S,k);dfs(j+1,S.map((x,i)=>x+(M[j][1]>>i&1)),k+1);}
 dfs(0,pairs.map(()=>0),0);return [b,c,Math.min(...max)];
}
return [1,2,3].map(d=>["gap","point","mixed"].map(mode=>{let l=W0.map(w=>solve(w,mode,d));return [d,mode,l.indexOf(null)>=0?"impossible":l.reduce((a,x)=>a+x[0],0),l.indexOf(null)>=0?"0":l.reduce((a,x)=>a*BigInt(x[1]),1n).toString(),l];}));})();
const checks=[[[1,"gap",31,"12230590464"],[1,"point",31,"72"],[1,"mixed",31,"13270501004673024"]],[[2,"gap",56,"7776"],[2,"point","impossible","0"],[2,"mixed",56,"29158815684096000"]],[[3,"gap","impossible","0"],[3,"point","impossible","0"],[3,"mixed",87,"9800000"]]];
if(JSON.stringify(report.map(L=>L.map(row=>row.slice(0,4))))!==JSON.stringify(checks))throw Error("read budgets");
```
