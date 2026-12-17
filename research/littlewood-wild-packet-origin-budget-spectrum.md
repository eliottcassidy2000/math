# Changing the origin in the split wild collision problem

[The p=23 complete census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b847f9fb5db2b79f101df31326e857393adf3375/sources/project11-fully-split-wild-determinant-minimum-at-twenty-three.md) has a gap at budget 19. There is an exact origin-change law for that census. It explains the gap *inside the orbit of the optimal witness*, not the census-wide absence of 19.

Use the [canonical antiderivative chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f122e1d045a6adaf640e588a48fef64a2a191096/sources/project11-hole-flow-antiderivative-and-root-budget.md), so G(0)=0, deg G≤p−1, g=[x^(p−1)]G is nonzero, and G′ on the nonzero sites is the packet inventory modulo p. Let v(b) be the least nonnegative representative of G′(b) for every b in F_p, including zero, and assume the nonzero sites really use these least representatives (no positive population divisible by p and no gratuitous p-packets). Suppose the critical set H={b:v(b)=0} has at least two elements and G is constant there with value λ. Put T=Σ_b v(b). The polynomial degree bound on G′ implies T≡0 mod p by summing powers over F_p.

Choose any a as the new zero and set G_a(x)=G(x+a)−G(a). Its leading coefficient is still g, and its nonzero sites have least populations v(x+a); all their holes are translates of H excluding a. They still have a common charge, now λ−G(a). Thus the new *exact* packet budget is T−v(a), and the spare requirement is exactly 1[G(a)≠λ]. Via the same named-pair lift, the number of nonzero integer roots is p(T−v(a))+1[G(a)≠λ] at every cluster depth. Choosing a critical site guarantees no spare at budget T. Finding a *cheaper* no-spare result in this orbit is exactly the problem of finding a noncritical preimage of the critical value. An origin change constructs a new inventory; it is not a claim that translating the original integer roots preserves the transcript.

For W<p initially, v(0)=p−W and T=p, so the entire below-p budget spectrum is p minus the **positive population values on the completed field**. More generally the same argument partitions all least-inventory models with these hypotheses into translation orbits; one can test a normalized representative and read every moving budget and spare flag by a single field evaluation per site. Positive populations divisible by p (or holes not all having the same value) are outside this reduction.

## Exact replay at 23

The minimum witness completes to mass 23 by inserting population 5 at the original zero; the only other nonunit positive population is 2 at site 8. The common critical value is 7, attained only at the five holes. Thus its 23 choices of origin give:
    
| packets | spare | origins |
|---:|---:|---:|
|18|1|1|
|21|1|1|
|22|1|16|
|23|0|5|

Dilation has the same spectrum. In particular the 20-packet no-spare inventory is not even a dilation and reanchoring of the 18-packet witness. A budget 19 in this orbit would require a completed population of 4, which is absent. Nothing here implies that other supports cannot yield that population.

```js
const p=23,M=x=>(x%p+p)%p,H=[2,11,20,21,22],m=Array.from({length:p},(_,x)=>x===0?5:H.includes(x)?0:x===8?2:1);
const I=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>i*j%p===1)||0);
const L=Array.from({length:p},(_,t)=>{let z=1,r=0;for(let j=1;j<p;j++){z=M(z*t);r=M(r+z*I[j]);}return r;});
const G=m.map((_,a)=>a===0?0:M(a*m.reduce((s,v,u)=>s+v*L[M(u*I[a])],0)));
const rows=m.map((v,a)=>({a,W:23-v,spare:+(G[a]!==G[H[0]]),G:G[a]}));
for(const a of rows){const h=H.filter(x=>x!==a.a).map(x=>M(x-a.a));if(!h.length)continue;let pop=Array.from({length:p},(_,u)=>m[M(u+a.a)]);
let charge=h.map(c=>M(c*pop.reduce((s,v,u)=>s+v*L[M(u*I[c])],0)));
if(!charge.every(v=>v===M(G[H[0]]-a.G)))throw Error("charge");}
console.log(rows.reduce((t,{W,spare})=>{let k=W+":"+spare;t[k]=(t[k]||0)+1;return t;},{}));
```
