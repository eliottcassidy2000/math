# One wrong pair report: exact small orders

In the [unknown-offset pair-report model](./littlewood-gilbreath-one-wrong-read-pair-bank.md), the sharp distinct-report counts at t=4,5,6,7,8,9 are respectively **impossible, 9, 10, 11, 13, 14**. Together with the earlier ceiling for t≥10 and the [all-feasible-order result for two or more errors](./riemann-gilbreath-distinct-pair-bank-many-wrong-reports.md), this closes the pair-bank cost under arbitrary wrong reports.

Use the graph distance test: every nontrivial cut needs at least three crossing and three uncut edges. At order four a balanced cut leaves at most two edges even in K4, and orders two and three fail the degree bound. The usual degree lower bound is ceil(3t/2). Equality means every degree three at even t, and exactly one degree four at odd t (place it at vertex zero). Exhausting those labelled graphs rejects equality at t=5,6,8, with respectively 3,70,19355 candidates in this convention. The following lists meet the lower bound or its one-edge increment:
```
5:  K5 minus one edge
6:  a five-cycle and its universal hub
7:  01 02 03 04 12 15 25 34 36 46 56
8:  01 02 03 04 12 13 14 25 36 47 56 57 67
9:  01 02 03 04 12 13 25 36 47 48 56 57 68 78
```

One short enumeration of degree-bound graphs:
```js
function test(t,E){
 for(let m=1;m<1<<(t-1);m++){
  const c=E.reduce((s,[i,j])=>s+((m>>i^m>>j)&1),0);
  if(c<3||E.length-c<3)return false;
 }
 return true;
}
function census(t){
 const d=Array(t).fill(3);if(t%2)d[0]++;
 let total=0,good=0;
 function go(E){
  const i=d.findIndex(x=>x>0);
  if(i<0){total++;good+=test(t,E);return;}
  const J=[];for(let j=i+1;j<t;j++)if(d[j])J.push(j);
  const r=d[i];d[i]=0;
  function pick(p,k,F){
   if(k===0){go(F);return;}
   for(let a=p;a<=J.length-k;a++){
    const j=J[a];d[j]--;pick(a+1,k-1,F.concat([[i,j]]));d[j]++;
   }
  }
  pick(0,r,E);d[i]=r;
 }
 go([]);return {total,good};
}
for(const t of [5,6,8])console.log(t,census(t));
```
The reports concern optional parities only, not integer overflow.
