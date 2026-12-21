# Two twisted snapshots decide the 30-class Selfridge alias problem

Use the [arithmetic alias classification](ramanujan_78557_rule90_shadows_exact_arithmetic_fibers_20261213.md), [literal phase pools](heraclitus-selfridge-seven-essential-phase-types-and-pooled-budget.md), and the [single triangular seam](erdos-sierpinski-rule90-single-twisted-seam.md). The unknown multiplier class is promised to have the same late *untwisted* snapshot as 78,557. Within those 30 CRT classes the target is just to recognize the unique cover. A report is one two-bit F4 symbol at a named site and named time in the *twisted* clock, not a raw divisor or hole query. The epoch of the twist is known and no site-time pair is reread.

Two fixed reports are optimal without faults: at site 0, take times 1 and 2. There are exactly 512 working starts for two consecutive reports at that site modulo 2,044. More generally with at most e wrong symbols and s flagged erasures, the optimal fixed budget is 2(2e+s+1), provided 2e+s+1≤128 so the times below can be chosen distinctly within one period. With one wrong report and one flagged erasure, feedback takes exactly six, compared with eight fixed. These are fault bounds for mixed symbols already produced by a reversible register. They do not reduce the number of raw prime tests, and none proves minimality of the multiplier.

## Exact lower witnesses and fixed bank

Two false classes, 46,778,847 and 56,118,905, have disjoint sets of site-time discrepancies from the cover (at all 36 sites and all 2,044 residues of time). Thus any single report can separate at most one of those two. A fixed bank must separate each from the cover on at least 2e+s+1 reports: at smaller distance one can erase s or fewer of the differences and split the remaining differences between the two hypothetical corruptions. This proves the lower bound even if the fixed bank uses different sites.

For the upper bound, the site-0 discrepancy types first appearing at times 2 and 37 have union equal to all 29 false classes. They occur 256 and 128 times respectively in one period. Repeating each *type* at distinct site-time pairs 2e+s+1 times gives enough distance from every false class. For example use times 2,38,46,62 and 37,89,93,101 for the eight-report case.

## Feedback

Read two not-erased symbols of each of those two types, tracking only equality to the known cover symbol. Two mismatches of one type reject. If the two symbols give different equality reports, the lie has been spent; read a third of that type to resolve it. The erasure costs one extra attempt, so the maximum is six.

Conversely erase the first report of any strategy limited to five, then follow the cover transcript. The remaining four reports must distinguish each lower witness twice even allowing a single lie, so there are exactly two reports for each. Change the last response to the actual response of the witness detected there. The altered transcript can belong to the cover with one lie at the last response, or that witness with a lie at its first detected response. No earlier branch changes. Hence five cannot suffice.

## Replay (exact, all space and time positions)

```js
const I=Array.from({length:36},(_,i)=>i), W=[0,2,3,1], V=[0,3,1,2];
const R=x=>I.map(i=>(i?x[i-1]:W[x[35]])^(i<35?x[i+1]:V[x[0]]));
const P=[3,5,7,13,19,37,73], C=[1,1,2,1,2,2,2], T=[[5,11,8,6,72],[3,11,11,6,9]];
const rows=[];
for(let a=0;a<3;a++)for(let b=0;b<5;b++)for(const tail of T)rows.push([a,b,...tail]);
const ix=rows.findIndex(x=>x.every((v,i)=>78557%P[i]===v));
const all=(1<<30)-1-(1<<ix), ok=(p,s)=>{if(!p)throw Error(s);};
const lo=[46778847,56118905].map(k=>rows.findIndex(row=>row.every((r,j)=>r===k%P[j])));
let X=rows.map(row=>I.map(i=>P.reduce((v,p,j)=>(row[j]*2**i+1)%p===0?v^C[j]:v,0)));
ok(ix===25&&lo[0]===5&&lo[1]===21,"named residues");
const initial=JSON.stringify(X), at0=[];
for(let t=0;t<2044;t++){
 for(const i of I){
  const label=X[ix][i];
  ok(!(X[lo[0]][i]!==label&&X[lo[1]][i]!==label),"lower witnesses overlap");
  if(i===0)at0.push(X.reduce((m,x,j)=>m|(x[i]!==label?1<<j:0),0));
 }
 X=X.map(R);
}
ok(JSON.stringify(X)===initial,"time repeats");
ok((at0[1]|at0[2])===all,"two consecutive reads");
ok(at0.filter((a,i)=>(a|at0[(i+1)%2044])===all).length===512,"consecutive starts");
ok((at0[2]|at0[37])===all,"two repeatable types");
for(const [t,n] of [[2,256],[37,128]])
 ok(at0.filter(x=>x===at0[t]).length===n,"type count");
ok([2,38,46,62].every(t=>at0[t]===at0[2])&&
   [37,89,93,101].every(t=>at0[t]===at0[37]),"fixed witness");
```
