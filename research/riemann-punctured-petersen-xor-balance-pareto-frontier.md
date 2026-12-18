# Puncturing the Petersen bank changes the middle balance tradeoff

Take the [six-register balance frontier](https://github.com/eliottcassidy2000/math/blob/142ba7c024fb50bb1967ccca03dfaed7ed1e8409/research/riemann-petersen-xor-balance-pareto-frontier.md) and delete its distinguished balance bit from the five original reports. Checks can still compute it as the XOR of those five, up to complement. Two wrong reports still require distance five. The exact minimum number of unbalanced checks at each width is:

| Added XORs | Repeats | Repeats, mild | Distinct | Distinct, mild |
|---:|---:|---:|---:|---:|
| 8 | 6 | 6 | 6 | 6 |
| 9 | 4 | 4 | 4 | 4 |
| 10 | 3 | 3 | 4 | 4 |
| 11 | 2 | 2 | 5 | 5 |
| 12 | 0 | 0 | 6 | 6 |

The surprise is the middle row at width 9: the punctured bank can fit four mildly unbalanced checks and five fair ones, without restoring the deleted bit or duplicating a report. One bank is [15,23,27,29,1,2,4,8,16]. Its four pair checks each touch the missing sixth address: it codes the missing bit together with four of the surviving coordinates. In the full bank at width 8, allowing only mild unbalance instead costs five unbalanced checks. So “add one copy of the balance bit” gives the correct unrestricted minima if copies are allowed, but misses a gain under the mildness restriction.

The same 30 named differences suffice; their original distance is now the population count on the retained five coordinates. The code changes only that demand and the expected results. See [punctured endpoint proof](https://github.com/eliottcassidy2000/math/blob/74813fcdef70823b7b2afd41a07de52f148db0d1/research/heraclitus-punctured-petersen-two-fault-fair-xor-frontier.md) and the [pair-only all-distance model](https://github.com/eliottcassidy2000/math/blob/d05b869a86ff3b26468b9bbdfa8d2731dad3efcb/research/littlewood-petersen-pair-only-all-distance-cut-frontier.md).

```js
const T=Array.from({length:5},(_,i)=>32|(1<<i)|(1<<((i+1)%5)));
const R=[...T,...T.map((x,i)=>(x^32)|(1<<((i+3)%5)))];
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const D=[...new Set(R.flatMap((x,i)=>R.slice(i+1).map(y=>x^y)))];
const need=D.map(d=>5-pop(d&31));
if(D.length!==30||[1,2,3,4].map(k=>need.filter(v=>v===k).length).join()!=="5,10,10,5")throw Error("punctured difference palette");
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
const expect=[[6,6,6,6],[4,4,4,4],[3,3,4,4],[2,2,5,5],[0,0,6,6]];
for(let w=8;w<=12;w++){
 const got=[[false,false],[true,false],[false,true],[true,true]].map(([m,d])=>solve(w,m,d));
 if(got.map(r=>r[0]).join()!==expect[w-8].join())throw Error(w);
 console.log(w,got);
}```
