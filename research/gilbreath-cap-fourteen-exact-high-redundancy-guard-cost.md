# Exact guard costs for high redundancy at gap cap 14

Use the 66 extremal 253-site templates from [the cap-14 census](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md), with their forced old phase through 89#. The task is to give every omitted even offset inside the template and in both 14-unit collars at least t distinct odd-prime divisibility checks. Keep parity free. This extends [the cap-12 calculation](https://github.com/eliottcassidy2000/math/blob/dea31a170c1fbf0424884a7defd1f61259de0201/research/gilbreath-cap-twelve-exact-three-erasure-and-saturated-guard-cost.md). It concerns CRT certificates, not finding simultaneous primes.

| Templates | Omitted even sites | Exact extra primes at t=5 | Exact extra primes for t≥6 |
|---:|---:|---:|---:|
| 10 | 657 | 1812 | 657t−1473 |
| 2 | 657 | 1811 | 657t−1474 |
| 2 | 657 | 1812 | 657t−1474 |
| 32 | 662 | 1826 | 662t−1484 |
| 12 | 662 | 1825 | 662t−1485 |
| 6 | 662 | 1826 | 662t−1485 |
| 2 | 662 | 1825 | 662t−1486 |

For 56 templates, the linear formula already applies at t=5. For the other ten, its sole shortfall at t=5 is one excess check on a uniquely oversupplied site in the already-fixed old wheel. No additional loss from overlapping new groups is needed.

## Proof and exact replay

Let D be the diameter, and let c_i be the number of old odd primes guarding omitted even site i. An odd prime above (D+28)/2 cannot share guards between any two sites: their differences are even, and the smallest possible nonzero even multiple of such a prime exceeds D+28. Fresh singleton guards can always be supplied by sufficiently large primes avoiding all marked offsets.

Every new prime p picks at most one of its residue classes, and that class must contain no marked site. If its largest allowed group has size M_p, this can save at most M_p−1 compared with buying M_p singletons. Thus a lower bound is
    
    C(t) = Σ_i max(0,t−c_i) − Σ_(p>89, M_p≥2)(M_p−1).
    
Equality holds if one largest group from every sharing prime can be packed into the residual site capacities max(0,t−c_i). The replay exhibits such a packing at t=5 for *all* 66 templates. The same choices work at every larger t. Once t≥6 all old witnesses count, and C(t) is exactly the linear expression shown. For the ten exceptions, one c_i=6 makes C(5) one larger than its extrapolated linear form. This argument leaves t≤4 open in this note.

Paste this JS after obtaining T, the 66 normalized template lists. The search orders primes by the number of currently possible maximum groups, but tries all options if needed; it certifies existence rather than estimating density.

~~~js
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,j)=>j+2).every(q=>p%q);
const mod=(x,p)=>(x%p+p)%p;
let hist={};
for(const w of T){
 const D=w.at(-1), marks=new Set(w), O=[];
 for(let h=-14;h<=D+14;h+=2)if(!marks.has(h))O.push(h);
 let old=new Uint8Array(O.length), S=0, banks=[];
 for(let p=3;p<=(D+28)/2;p+=2)if(prime(p)){
   const F=new Set(w.map(x=>mod(x,p))),G=Array.from({length:p},()=>[]);
   O.forEach((x,i)=>{const r=mod(x,p);if(!F.has(r))G[r].push(i)});
   if(p<=89){
     const R=G.filter((g,r)=>!F.has(r));
     if(R.length!==1)throw Error("old phase");
     for(const i of R[0])old[i]++;
   } else {
     const m=Math.max(...G.map(g=>g.length));
     if(m>=2){S+=m-1;banks.push(G.filter(g=>g.length===m))}
   }
 }
 const cap=old.map(v=>Math.max(0,5-v));
 function visit(L){
    if(!L.length)return true;
    let i=-1, best=null;
    for(let j=0;j<L.length;j++){
      const rows=L[j].filter(g=>g.every(x=>cap[x]>0));
      if(!rows.length)return false;
      if(!best||rows.length<best.length){i=j;best=rows}
    }
    for(const g of best){
      for(const x of g)cap[x]--;
      const ok=visit(L.filter((_,j)=>j!==i));
      for(const x of g)cap[x]++;
      if(ok)return true;
    }
    return false;
 }
 if(!visit(banks))throw Error("maximum group does not pack");
 const credit=S+old.reduce((s,x)=>s+x,0), excess=old.reduce((s,x)=>s+Math.max(0,x-5),0);
 const key=[O.length,credit,excess].join();
 hist[key]=(hist[key]??0)+1;
}
const want={"657,1473,0":10,"657,1474,0":2,"657,1474,1":2,
            "662,1484,0":32,"662,1485,0":12,"662,1485,1":6,"662,1486,1":2};
if(Object.keys(hist).length!==7 || Object.keys(want).some(k=>hist[k]!==want[k]))
 throw Error(JSON.stringify(hist));
~~~

In the sitewise reporting model, t witnesses tolerate t−1 erasures. More generally e wrong bits and f erasures require precisely t=2e+f+1 witnesses if a noncomposite site is modeled by an all-zero true report. Necessity and sufficiency are Hamming-ball separation after erasing f of the distinguishing positions. This does not address schemes that infer one site's reports from another's or exploit correlations in the actual start progression.
