# The mod-eleven correction distribution factors at wheels 19 and 23

The [mod-eleven wheel peaks](https://github.com/eliottcassidy2000/each-problem/blob/a7043232334209116dcd52a1bd08535f71f2b075/gilbreath/mod-eleven-wheel-period-and-two-translation-peaks.md) identify the two largest translations. The **entire distribution** can be computed from a wheel 437 times smaller. The reduction also explains why mean corrections need not rank like the eventual slopes.

Write P=111546435 and P₀=P/(19·23)=255255. Use the [three slope winners](https://github.com/eliottcassidy2000/math/blob/e5273508593739eebf93b11d9ff6cfb1f72694d3/research/gilbreath-mod-eleven-tent-exact-three-scale-slopes.md), selected by s modulo 105. For each s let D be the product of the primes among 19,23 dividing s. Both primes allow **all** normalized translations on all three winning words when they do not divide s; verify directly from the target offsets. If one divides s, it requires m=0 at that prime. Thus
```
M_P(s) = D · M_(P₀)(s/D mod P₀).
```
Indeed write m=Dm' and cancel D at the remaining wheels. No higher-wheel condition on m' remains, and division by D preserves the selected slope class.

For uniform s modulo P, the two divisibility flags are independent Bernoulli variables with probabilities 1/19 and 1/23. Conditional on them, s/D modulo P₀ is uniform, since multiplication by D is invertible at P₀. This still holds conditional on the slope class, since it is defined only by divisibility by primes in P₀. Consequently the full law in each slope class is the reduced law multiplied by an independent random factor obtained by multiplying 19 and/or 23 with those probabilities. In particular the jth moment is multiplied by
```
((18+19^j)/19) ((22+23^j)/23).
```
This gives the exact histogram from a 255,255-class replay, with no 111-million-class search.

## Exact mean translation by slope

```
slope   mean M_P                           reduced class count
352     5,584,410/2,737 ≈ 2040.34             170170
216     7,508,908,575/1,641,809 ≈ 4573.56       82654
200     30,944,025/5,681 ≈ 5446.93              2431
all     1,955,823,885/676,039 ≈ 2893.06        255255
```
The smallest slope actually has the largest average correction. Multiply by 50 for the mean **span** correction. These are averages of the minimum admissible translation over scale residues, not frequencies of prime tuples.

The replay records reduced histograms and checks the reduced first and second moments. It uses direct positivity and wheel admissibility, retaining the exact scale residue in each projection.
```js
const ps=[3,5,7,11,13,17], P=ps.reduce((a,b)=>a*b,1), d=11;
const inc=[0,...Array.from({length:d},(_,i)=>i+1),...Array.from({length:d},(_,i)=>d-i),0];
const shape=w=>{let z=[0],j=0;for(const v of inc)z.push(z.at(-1)+(v?((w>>j++&1)?v:-v):0));const b=Math.min(...z);return z.map(x=>x-b)};
const mask=(w,p)=>Array.from({length:p},(_,m)=>m).filter(m=>{let t=0,b=1;for(const x of shape(w)){t=(t+2*(x+m))%p;b|=1<<t}return b!==(1<<p)-1});
const winner=s=>s%3?3722040:s%105?2708826:611675;
const mod=(a,b)=>((a%b)+b)%b;
const W=[3722040,2708826,611675], saved=W.map(w=>ps.map(p=>{
 const m=mask(w,p);
 return Array.from({length:p},(_,s)=>s?m.reduce((b,x)=>b|(1<<(s*x%p)),0):1);
}));
const out=W.map(()=>({count:0,sum:0,sq:0,max:0,first:0,distribution:{}}));
let sum=0;
for(let s=0;s<P;s++){
 const j=s%3?0:s%105?1:2;
 const k=out[j],R=ps.map((p,i)=>saved[j][i][s%p]),G=ps.reduce((g,p,i)=>R[i]===1?g*p:g,1);
 let m=G;while(!ps.every((p,i)=>(R[i]>>m%p)&1))m+=G;
 k.count++;k.sum+=m;k.sq+=m*m;
 if(m>k.max){k.max=m;k.first=s;}
 k.distribution[m]=(k.distribution[m]??0)+1;sum+=m;
}
if(sum!==193820385 ||
  out.map(x=>[x.count,x.sum,x.sq].join(':')).join(';')!==
  '170170:91128180:1686370843260;82654:99216810:2415555695700;2431:3475395:122362561125')
  throw Error('moment ledger');
```
