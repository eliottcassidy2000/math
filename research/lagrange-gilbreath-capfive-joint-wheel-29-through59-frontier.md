# Joint wheel phases: a graph obstruction and a separate packing frontier

**FINITE-EXACT.** In [the fixed-cap primitive compiler](https://github.com/eliottcassidy2000/math/blob/96b753a952173a757ea3119d9e8e02983266c1ee/research/cauchy-gilbreath-wheel-restriction-primitive-exactness.md), keep the original 527→622 frame, half-span 625, half-gap cap 5 and local cutoff 39. Require any subset of the eight added primes 29, 31, 37, 41, 43, 47, 53, 59. Distinguish the existence of a carrier (no difference observations) from the maximum marked packing product.

For the carrier, a subset is feasible **iff** it avoids the four incompatible pairs (29,37), (29,41), (29,43), (31,47). There is no new minimal obstruction at order three or higher for this tested menu. The inclusion-maximal feasible sets and their packing optima are:

| Maximal added set | Joint phases | Best marked product |
| --- | ---: | ---: |
| 29,31,53,59 | 18 | 294,912 |
| 29,47,53,59 | 44 | 2,097,152 |
| 31,37,41,43,53,59 | 8 | 12,288 |
| 37,41,43,47,53,59 | 8 | 49,152 |

With exactly 0,1,…,6 added primes, the best products across all sets and phases are
```
339738624  226492416  56623104  14155776  4718592  589824  49152
```
The peak with four primes uses {43,47,53,59}, not an inclusion-maximal wheel. The best six-prime phases, for 37,41,43,47,53,59 in that order, are (1,28,10,7,52,1) and (1,28,24,6,17,41). Thus the two largest compatible prime sets have equally many root phases but differ by a factor of four in their best packing products.

## Exact test

Within a fixed phase, the sorted allowed sites give a carrier exactly when the pinned endpoints are retained and no consecutive allowed gap exceeds five. A newly added prime deletes sites and cannot repair such a gap, so recursively search only feasible prefixes of prime selections, allowing each prime to be either omitted or used at any viable phase. The 938 feasible phase labels, including the empty case, are exhausted by the replay below. Check whether each set is feasible, then test each feasible phase with the full capped packing compiler. Restricting every branch of each old primitive and every ordinary connector is exact here by the fixed-cap factorization theorem; it would not be enough at a larger cap. The graph is an exact statement about carrier feasibility on this menu, not a pairwise criterion for a particular observation word or general wheels.

## Replay

Take the linked Cauchy code through the definition of `run` (before `function row`). Rename its input to `run(P)` and replace the initial `good` function with `let good=s=>P.every(([p,r])=>(r+2*s)%p);` keeping the rest of the function unchanged. Append:
```js
const pr=[29,31,37,41,43,47,53,59],B=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const ok=A=>A[0]===0&&A.at(-1)===625&&A.every((x,j)=>!j||x-A[j-1]<=5);
const F=pr.map(p=>Array.from({length:p},(_,r)=>({r,A:B.filter(s=>(r+2*s)%p)})).filter(o=>ok(o.A)));
const table=[];
function visit(i,A,Phi){
 if(i===pr.length){table.push(Phi);return;}
 visit(i+1,A,Phi);
 for(let {r} of F[i]){let C=A.filter(s=>(r+2*s)%pr[i]);if(ok(C))visit(i+1,C,Phi.concat([[pr[i],r]]));}
}
visit(0,B,[]);
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n}, by=Array.from({length:256},()=>[]);
for(let O of table){let X=O.reduce((x,[p,r])=>x|1<<pr.indexOf(p),0);by[X].push(O);}
const minimal=[],maximal=[];for(let x=1;x<256;x++){
 if(!by[x].length&&pr.every((p,i)=>!(x>>i&1)||by[x^(1<<i)].length))minimal.push(pr.filter((p,i)=>x>>i&1));
 if(by[x].length&&pr.every((p,i)=>(x>>i&1)||!by[x|(1<<i)].length))maximal.push([pr.filter((p,i)=>x>>i&1),by[x].length]);
}

const peak=Array.from({length:7},()=>({best:0n,num:0,ex:null}));
const profile=new Map, top=[];
for(const phi of table){
 const v=run(phi),t=peak[phi.length];if(v>t.best){t.best=v;t.num=1;t.ex=phi;}else if(v===t.best)t.num++;
 const id=phi.map(x=>x[0]).join(",");
 if(!profile.has(id)||profile.get(id).best<v)profile.set(id,{best:v,num:1,ex:phi});else if(profile.get(id).best===v)profile.get(id).num++;
 if(phi.length===6)top.push([phi,String(v)]);
}
const encode=x=>JSON.parse(JSON.stringify(x,(a,b)=>typeof b==="bigint"?String(b):b));
if(table.length!==938||JSON.stringify(minimal)!=="[[29,37],[29,41],[29,43],[31,47]]"||
  peak.map(x=>String(x.best)).join()!=="339738624,226492416,56623104,14155776,4718592,589824,49152")throw Error("joint census");
console.log(encode({peak,top,maximal:maximal.map(([A,m])=>[A,m,profile.get(A.join(","))])}));
```
No prime adjacency or prime realizability is asserted.
