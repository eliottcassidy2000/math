# Certifying the exceptional Gilbreath driver with 49 coarse raw gaps

The [coarse-right-edge million-append audit](https://github.com/eliottcassidy2000/abstract-structures/blob/8ffde6fc83a10b3e18138e1be29041a2b3b0d483/concepts/marked-path-jet-comparison/gilbreath-million-coarse-right-edge-one-repair.md) has a unique exit ambiguity at the append ending at 11,116,333. On the preceding edge ending at 11,116,307, the depth-139 driver was reported as {4,6}; reading it as 4 repairs the exit.

That **old driver 4 is determined even after coarsening 49 of its 140 raw half-gaps**. Report only the width-four band and parity on the 49 named sites, and keep the other 91 inputs exact. Every one of the 2^49 independent completions returns the same value 4; no assumption of primality of the alternative completions is imposed. This supplies the missing comparison using coarse raw data, conditional on the other right-edge reports in the million-append certificate. It does not construct those other reports from raw bands or prove infinite renewal.

As a control, if only one raw gap at a time is changed to the other same-band value, 97 raw sites can be varied. The depth-139 values across these 97 single changes are 0,2,4,6,8 with multiplicities 5,3,86,2,1. In particular the band choices are not all innocuous, and no independence assumption about their effects is used below.

## Noninteracting finite supports

Index the raw half-gaps left-to-right, with the oldest at zero. Partition the 49 coarse sites into nine clusters as in the replay. For one cluster, enumerate its assignments treating all other sites as exact, and mark at each depth the union of changed positions over those assignments. Every cluster has exactly rejoined the observed row by its designated depth, all at or before row 40.

Distinct marked supports have distance at least two at every row where both are live. Therefore no adjacent input pair to the next absolute-difference update can contain a change from two clusters. An induction shows that every row of an arbitrary simultaneous completion consists of the observed row with individual cluster changes pasted at their own marked cells. After row 40 the entire row, not just the target driver, is fixed. Thereafter no extra report is required to read the target.

The proof is a finite propagation-certificate version of the arithmetic tensor overlap rule: divide unknowns into correlated local factors, check each factor exactly while the two-input seams are disjoint, and only then take the product of their completion sets. It differs from approximating each uncertain cell separately at every row. The absolute differences inside each factor are fully nonlinear.

## Independent replay

```js
const first=11113919,last=11116307;
const cluster=[[[0],10],[[28],5],[[122,126,127,129,130,132,133,138],19],[[4],2],[[104,105,106,107,108,110,113,114],26],[[19,20,22,23,33,34,35,37],18],[[86,87,89,90,91,93,94],24],[[66,67,68,69,71,72,73,77],19],[[42,46,47,48,50,51,53],40]];
const mod=new Uint8Array(last-first+1);
for(let p=2;p*p<=last;p++){
 let prime=true;for(let q=2;q*q<=p;q++)if(p%q===0){prime=false;break}
 if(prime)for(let n=Math.max(p*p,Math.ceil(first/p)*p);n<=last;n+=p)mod[n-first]=1;
}
const prime=[];for(let u=first;u<=last;u++)if(!mod[u-first])prime.push(u);
const a=prime.slice(1).map((u,i)=>(u-prime[i])/2);
const opts=a.map(x=>x>=4?x^2:x);
function rows(u){
 u=u.slice();const out=[];
 while(u.length){out.push(u.slice());
  for(let i=0;i<u.length-1;i++)u[i]=Math.abs(u[i+1]-u[i]);
  u.pop();
 }
 return out;
}
const R=rows(a),P=[];
if(a.length!==140 || R[139][0]!==4)throw Error("raw fixture");
for(const [I,d] of cluster){
 const live=Array.from({length:d},()=>new Set());
 for(let m=0;m<(1<<I.length);m++){
  const t=a.slice();
  I.forEach((i,j)=>{if(opts[i]===a[i])throw Error("not a pair");
   if((m>>j)&1)t[i]=opts[i];
  });
  const S=rows(t);
  if(S[d].some((v,i)=>v!==R[d][i]))throw Error("does not rejoin");
  for(let k=0;k<d;k++)
   S[k].forEach((v,i)=>{if(v!==R[k][i])live[k].add(i)});
 }
 P.push(live);
}
for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
 const d=Math.min(P[i].length,P[j].length);
 for(let k=0;k<d;k++)for(const x of P[i][k])
  for(const y of P[j][k])if(Math.abs(x-y)<=1)throw Error("interacting cones");
}
const union=cluster.flatMap(([a])=>a);
if(union.length!==49||new Set(union).size!==49)throw Error("mask budget");
const hist={};
for(let i=0;i<a.length;i++)if(opts[i]!==a[i]){
 const b=a.slice();b[i]=opts[i];const d=rows(b)[139][0];hist[d]=(hist[d]||0)+1;
}
if([0,2,4,6,8].map(x=>hist[x]).join()!=="5,3,86,2,1")throw Error("single flip census");
```
