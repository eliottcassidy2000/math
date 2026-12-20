# Exact gap-read budgets at every deadline from row 80 to row 128

[Hadamard’s order-eight obstruction](https://github.com/eliottcassidy2000/math/blob/8894203d7b67ef97c74e0b7241e99ce5c4c77160/research/hadamard-gilbreath-wheel47-higher-order-obstruction-lifetimes.md) measures the largest minimal false support. That is not the number of reads needed. Here is the exact acquisition staircase for certifying the **actual** row, with the standard bands, parities, starting prime 3 and linked odd wheel through 47 on the 262,144-gap fixture. No terminal prime is supplied as data. A *read* below is one named exact raw gap magnitude. The fault column is for a **fixed** set of distinct reads that must tolerate any one announced erasure, not an adaptive fallback or an interval sum.

| Row | Largest minimal bad support | No-fault minimum | Number of minimum banks | One-erasure fixed minimum | Number of those minimum banks |
|---:|---:|---:|---:|---:|---:|
| 80 | 8 | 23 | 3145728 | 50 | 324 |
| 81 | 4 | 21 | 262144 | 46 | 18 |
| 83 | 4 | 20 | 131072 | 44 | 18 |
| 84 | 4 | 18 | 32768 | 40 | 18 |
| 85 | 4 | 18 | 131072 | 39 | 36 |
| 86 | 4 | 17 | 65536 | 37 | 36 |
| 88 | 4 | 14 | 4096 | 31 | 6 |
| 89 | 2 | 13 | 1024 | 29 | 1 |
| 90 | 2 | 11 | 256 | 25 | 1 |
| 92 | 2 | 10 | 128 | 23 | 1 |
| 94 | 2 | 9 | 64 | 21 | 1 |
| 96 | 2 | 7 | 16 | 17 | 1 |
| 97 | 2 | 5 | 8 | 12 | 1 |
| 104 | 2 | 5 | 16 | 11 | 1 |
| 108 | 2 | 5 | 32 | 10 | 1 |
| 110 | 2 | 4 | 16 | 8 | 1 |
| 114 | 2 | 3 | 8 | 6 | 1 |
| 116 | 2 | 2 | 4 | 4 | 1 |
| 118 | 2 | 1 | 2 | 2 | 1 |
| 128 | 0 | 0 | 1 | 0 | 1 |

Between listed rows the **minimum read counts** are unchanged. At row 80, keeping only pair supports would predict 20 reads (43 with erasure) instead of 23 (50). But the single irreducible eight-gap support does **not** increase either minimum by itself. Removing just that support, while retaining the other minimal ones, enlarges the no-fault minimum family from 3,145,728 to 4,194,304, and doubles the one-erasure minimum family from 324 to 648. So the order-eight obstruction rules out otherwise optimal *choices* even when it does not change their size. By row 89 the pair graph suffices; row 110 recovers the four disjoint pairs and the familiar 4/8 fixed budgets. The last survivor at rows 118 through 127 is the midpoint pair [224658,224659]; one exact read is enough there, and at 128 none is needed.

## Reduction and replay

Use the actual-reference, 6379-group [live-frontier replay](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md), which considers all 110,284 nonempty local choices. A choice with first coalescence at depth c contributes its edit support to the necessary clauses at every depth t<c. A named-read bank must hit each such support. Conversely, if it hits every bad local support, the remaining local options are all good; the live-frontier cut prevents joint differences across separate groups. With one erased report a fixed bank must hit each support **twice**, which is also sufficient. Discard supersets of bad supports; then solve and count within each independent group and multiply the numbers of optimal banks. An adaptive policy on the honest transcript cannot improve the no-fault minimum, since every unhit compatible tape would follow that transcript unchanged.

In the linked replay change `if(lastLife>112)late.push` to `if(lastLife>79)late.push` and feed the resulting list of 4,555 triples `[group,life,edits]` into the solver below. The branch partitions solutions by the *first selected vertex* in one unsatisfied clause, so it counts banks without duplication. I also verified rows 80, 88, 89, 110, 127 and 128 independently by enumerating every subset within each active group (at row 80 the largest active ground set has only nine coordinates).

```js
function table(L){
 function canon(R){
   const M=new Map();for(const [d,a] of R){if(!d)continue;const key=a.join();const x=M.get(key);if(!x||x[0]<d)M.set(key,[d,a]);}
   const V=[...M.values()].sort((a,b)=>a[1].length-b[1].length||b[0]-a[0]||a[1].join().localeCompare(b[1].join()));
   return V.filter(([d,E],i)=>!V.slice(0,i).some(([t,A])=>t>=d&&A.every(x=>E.includes(x))));
 }
 function solve(R,M){
   R=canon(R);if(!R.length)return [0,1n,[]];if(R.some(([k,a])=>k>a.length))return [Infinity,0n,[]];
   const key=R.map(([k,a])=>k+':'+a.join()).join(';');if(M.has(key))return M.get(key);
   const [_d,F]=R.reduce((a,b)=>a[1].length-a[0]<=b[1].length-b[0]?a:b);
   let c=Infinity,ways=0n,mask=[],skip=new Set();
   for(const x of F){
      const V=R.map(([k,a])=>[k-Number(a.includes(x)),a.filter(z=>z!==x&&!skip.has(z))]);
      const [s,n,T]=solve(V,M);
      if(s+1<c){c=s+1;ways=n;mask=[x,...T];}else if(s+1===c)ways+=n;
      skip.add(x);
   }
   const r=[c,ways,mask];M.set(key,r);return r;
 }
 function row(t){
   const g=new Map();for(const [i,d,E] of L)if(d>t){if(!g.has(i))g.set(i,[]);g.get(i).push(E);}
   let m=0,l=0,w=1n,u=1n,max=0,n=0,bank=[],erased=[];
   for(const a of g.values()){
    const E=canon(a.map(z=>[1,z]));n+=E.length;for(const [,x] of E)max=Math.max(max,x.length);
    const [c,k,T]=solve(E,new Map()),[j,b,U]=solve(E.map(([,x])=>[2,x]),new Map());
    m+=c;l+=j;w*=k;u*=b;bank.push(...T);erased.push(...U);
   }
   return {t,max,n,active:g.size,r:m,ways:w.toString(),eras:l,erasWays:u.toString(),bank,erased};
 }
 return Array.from({length:49},(_,i)=>row(80+i));
}
const R=table(late);
if(R[0].r!==23||R[0].ways!=="3145728"||R[0].eras!==50||R[0].erasWays!=="324"||
   R[9].r!==13||R[30].r!==4||R[30].eras!==8||R[48].r!==0)throw Error("deadline table");
const M=late.filter(([g,d,B])=>d>80&&!late.some(([h,e,A])=>g===h&&e>80&&A.length<B.length&&A.every(v=>B.includes(v))));
const X=table(M.filter(x=>x[2].length<8))[0],Y=table(M.filter(x=>x[2].length===2))[0];
if(X.ways!=="4194304"||X.erasWays!=="648"||Y.r!==20||Y.eras!==43)throw Error("omitted clauses");
```

This is a finite observation budget relative to the actual row, not worst-case identification of all possible row outputs and not an asymptotic renewal proof.
