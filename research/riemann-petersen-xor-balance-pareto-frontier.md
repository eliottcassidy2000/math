# How much balance can a short Petersen XOR repair keep?

For the [six-sign register](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md) with two adversarial errors across original and added signs, build on the [seven-XOR bound](https://github.com/eliottcassidy2000/abstract-structures/blob/f591222a41bcf8cc60cc7549b02feba2f51762d0/concepts/exact-vs-noisy-traces/projective-plane-petersen-flag-xor-vs-nonlinear-repair.md), the [eleven-fair-XOR endpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/fae8d774d47711fc624bba3d99105e9ea89f3910/concepts/exact-vs-noisy-traces/petersen-fair-xor-checks-repeat-singletons.md), and [balanced Boolean repairs](https://github.com/eliottcassidy2000/math/blob/e5caf92dc81232952e2eb9332e077bd499da4d3b/research/cauchy-project-zeros-petersen-balanced-fault-columns.md).

Here is the exact minimum number of *unbalanced* new checks. “Mild” allows 4–6 but forbids 3–7; all other checks are 5–5. “Distinct” excludes repeating a check up to complement, but allows copies of original physical coordinates as separate reports.

| Appended XORs | Repeats allowed | Repeats, mild | Distinct | Distinct, mild |
|---:|---:|---:|---:|---:|
| 7 | 6 | 6 | 6 | 6 |
| 8 | 4 | 5 | 4 | 5 |
| 9 | 3 | 3 | 3 | 4 |
| 10 | 2 | 2 | 4 | 4 |
| 11 | 0 | 0 | 5 | 5 |

In particular, **eight checks can buy four fair columns, but only by accepting a 3–7 split**. A minimum-length mild bank uses the six edges of a literal K_{2,3} on the original coordinate set and the singleton at the sixth vertex. If repeated masks are forbidden, nine checks with three unbalanced columns is optimal over *all* bank sizes: at most six distinct fair masks exist, so any larger bank must be more unbalanced.

## Translate the mild problem into a weighted cut problem

All rows have weight three, so complementary six-bit masks give complementary reports. There are six singleton checks up to complement, all fair; fifteen pair checks, all mildly unbalanced; and ten triple checks, all 3–7. The uniform 2-(6,3,2) incidence makes a pair XOR have six ones. In the mild case put b_i loops-as-singletons at each coordinate and let m_ij be the multiplicity of each pair check. For a difference support S, appended distance is the sum of the b_i on S plus the multiplicity of the edge cut of S. Every two- and four-set is an actual difference support. Require this value to be at least 3 for each two-set and at least 1 for each four-set. In the unrestricted case a triple check instead contributes the parity of its intersection with S. The formulation distinguishes true distance from marginal balance, as in the [Pasch trade atlas](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md). It is a finite observer result, not an arithmetic or shtuka gluing claim.

## Exact exhaustive replay

Masks 1 through 31 are all nonconstant checks modulo complement. Enumeration proceeds by multiset, not ordered bank, and prunes only when even all remaining columns could not meet a distance demand. Each returned bank itself checks the upper bound. The same code handles distinct banks by advancing one extra position after each choice.

```js
const T=Array.from({length:5},(_,i)=>32|(1<<i)|(1<<((i+1)%5)));
const R=[...T,...T.map((x,i)=>(x^32)|(1<<((i+3)%5)))];
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const D=[...new Set(R.flatMap((x,i)=>R.slice(i+1).map(y=>x^y)))];
const need=D.map(d=>5-pop(d));
if(D.length!==30||need.filter(v=>v===3).length!==15||need.some(v=>v!==1&&v!==3))throw Error("difference palette");
const M=Array.from({length:31},(_,i)=>i+1);
const imbalance=m=>Math.abs(R.reduce((s,r)=>s+(pop(m&r)&1),0)-5);
const B=M.filter(m=>imbalance(m)===0);
if([0,1,2].map(k=>M.filter(m=>imbalance(m)===k).length).join()!=="6,15,10")throw Error("balances");
const hit=Array.from({length:32},(_,m)=>D.map(d=>pop(d&m)&1));
function solve(width,mild,distinct){
 const A=M.filter(m=>imbalance(m)>0&&(!mild||imbalance(m)===1));
 const acc=Array(D.length).fill(0), chosen=[];
 function go(u,b,start){
   if(need.some((n,j)=>acc[j]+u+b<n))return false;
   if(!u&&!b)return true;
   const L=u?A:B;
   for(let k=start;k<L.length;k++){
     const m=L[k];chosen.push(m);
     hit[m].forEach((v,j)=>acc[j]+=v);
     if(go(u?u-1:0,u?b:b-1,u===1?0:k+Number(distinct)))return true;
     hit[m].forEach((v,j)=>acc[j]-=v);chosen.pop();
   }
   return false;
 }
 for(let u=0;u<=width;u++)if(go(u,width-u,0))return [u,chosen.slice()];
 return [Infinity,[]];
}
const expect=[[6,6,6,6],[4,5,4,5],[3,3,3,4],[2,2,4,4],[0,0,5,5]];
for(let w=7;w<=11;w++){
 const got=[[false,false],[true,false],[false,true],[true,true]].map(([m,d])=>solve(w,m,d));
 if(got.map(r=>r[0]).join()!==expect[w-7].join())throw Error(w);
 console.log(w,got);
}
```
