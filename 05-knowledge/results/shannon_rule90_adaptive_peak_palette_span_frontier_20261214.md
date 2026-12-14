# The adaptive Rule 90 rail has an exact palette–span frontier

This extends [the next-safe and fixed-peak theorem](shannon_rule90_adaptive_unit_gap_wheel_exact_jacobsthal_cost_20261214.md) and [Cauchy's minimum-symbol banks](https://github.com/eliottcassidy2000/math/commit/fdbf2ec117c343e985baa86d608ba29a7f2cb15e). The setting is the fixed alternating unit-gap rail at its optimal peak. It is a modular programming result, not a consecutive-prime construction.

For a set H of permitted one-write multipliers, give the safe-address edge a->a+h mod Q cost h for each h in H. With a free initial phase, the optimal asymptotic sum of multipliers per written one is the minimum directed cycle mean μ. An upper bound comes from repeating an optimal cycle and truncating it; removing cycles from any long write leaves a simple path of fewer than M safe states, establishing the matching lower bound up to an additive O(MG) on total multiplier sum. Zeros insert pauses. To convert multiplier cost into additive source span, multiply by 2B.

## A lower bound visible in the missing gap positions

If a cyclic next-safe gap has length not in H, its two endpoints cannot both be visited on a period of the lifted trajectory: visiting both would force the forbidden step, since no safe site lies between them. Put a matching of size ν on such forbidden adjacency edges of the safe circle. Replicate the matching through each of the w windings of any cycle. It forces at least wν omitted sites, so every bank has
```
μ >= Q/(M−ν).
```
In particular the unconstrained cost Q/M is attainable if and only if the bank contains *every* distinct next-safe gap. Full cost optimality and palette universality are different conditions.

At Q=105, the bank {3,9,15} omits exactly the two length-12 gaps, and those gaps are disjoint as pairs of endpoints. Hence its mean is at least 105/13. The cyclic gap arrays allow a 13-step winding: at one such gap merge 12 with the preceding 3, and at the other merge 12 with the following 3. All surviving steps are in {3,9,15}, proving equality for that bank.

## Exact minima at optimal peak

Palette size in the following table is an upper budget; each stated minimizer is unique as a set within its budget.
```
  Q    peak   palette budget    min mean     bank
105      15          3          105/13       3,9,15
105      15          4          7            3,9,12,15
1155     24          5          1155/113     3,9,15,18,24
1155     24          6          385/43       3,9,12,15,18,24
1155     24          7          77/9         3,6,9,12,15,18,24
5005     17          4          715/71       5,13,15,17
```
The minimum-size example bank {5,6,15,17} at Q=5005 instead pays 5005/488, versus 715/71=5005/497 for the better bank. Both examples attain the same feasible peak and use four symbols, yet every visit skipped still costs distance. With all next-safe symbols retained, Q=5005 pays only 91/27.

The table was located with [Karp's minimum-mean-cycle formula](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/29121.html) and certified independently below using integer reduced costs. Any universal bank at the optimal peak must contain G. When 3 divides Q, all safe states are in one residue class mod 3 and all its effective steps are multiples of 3. These facts justify the menu enumeration.

```js
const suite=[[105,3,105,13,[3,9,15]],[105,4,7,1,[3,9,12,15]],
 [1155,5,1155,113,[3,9,15,18,24]],[1155,6,385,43,[3,9,12,15,18,24]],
 [1155,7,77,9,[3,6,9,12,15,18,24]],[5005,4,715,71,[5,13,15,17]]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function graph(Q){
 const S=Array.from({length:Q},(_,i)=>i).filter(i=>gcd(i,Q)===1&&gcd((Q+2*i-1)%Q,Q)===1);
 const ix=new Int32Array(Q).fill(-1);S.forEach((x,i)=>ix[x]=i);
 const peak=Math.max(...S.map((x,i)=>(S[i+1]??S[0]+Q)-x)),U=Q%3?1:3, menu=[];
 for(let k=U;k<peak;k+=U)menu.push(k);
 const maps=Array.from({length:peak+1},(_,k)=>S.map(x=>ix[(x+k)%Q]));
 return {n:S.length,peak,menu,maps};
}
function cert(g,bank,p,q){
 const E=bank.flatMap(k=>g.maps[k].flatMap((v,u)=>v<0?[]:[[u,v,q*k-p]]));
 const D=new Int32Array(g.n);let round=0;
 for(;round<g.n;round++){
  let changed=false;for(const [u,v,w] of E)if(D[u]+w<D[v]){D[v]=D[u]+w;changed=true}
  if(!changed)break;
 }
 if(round===g.n)return -1; // negative cycle, so the proposed lower bound is false
 const out=Array.from({length:g.n},()=>[]),ind=new Int32Array(g.n),todo=[];
 for(const [u,v,w] of E)if(D[u]+w===D[v]){out[u].push(v);ind[v]++}
 for(let i=0;i<g.n;i++)if(!ind[i])todo.push(i);
 for(let i=0;i<todo.length;i++)for(const v of out[todo[i]])if(!--ind[v])todo.push(v);
 return +(todo.length<g.n); // zero reduced-cost cycle, attains the lower bound
}
for(const [Q,k,p,q,winner] of suite){
 const g=graph(Q);let count=0,good=0;
 function visit(i,bank){
  count++;const v=cert(g,[...bank,g.peak],p,q);if(v<0)throw Error([Q,k,bank]);
  good+=v;if(bank.length+1<k)for(let j=i;j<g.menu.length;j++)visit(j+1,[...bank,g.menu[j]]);
 }
 visit(0,[]);
 if(good!==1||cert(g,winner,p,q)!==1)throw Error([Q,k,count,good]);
 console.log(Q,k,count,good);
}
if(cert(graph(5005),[5,6,15,17],5005,488)!==1)throw Error("Cauchy's bank");
```
