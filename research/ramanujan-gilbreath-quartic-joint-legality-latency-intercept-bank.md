# The quartic wheel needs thirteen intercepts to certify both legality and worst latency

There are two different readouts on the quartic alias model. The legal-family read asks for existential stopping at a fixed intercept. Its phase lives modulo 2145. The fixed-origin latency read asks for the *first* stopping index j≥1 for every legal maximal marking. Its full intercept lives modulo 15015. Call a bank exact for latency if the maximum over its observed intercepts equals the full maximum **for every one of the 81 markings**. This is a certificate by observed maxima, not inference from an externally supplied or fitted latency formula.

An exact latency bank needs **eight** full intercepts. A bank exact for both latency and legality needs **thirteen**, not sixteen. There are exactly 105^5 optimum unordered full-intercept joint banks. The qualifying banks are modular witness sets, not prime experiments.

## How the two exact atlases overlap

The [fixed-origin census](https://github.com/eliottcassidy2000/math/commit/ac4a2f0c3ee73cc0c1f55ddd5e25f9ac516c06e2) gives the worst height for each of the 81 maximal patterns. Retain the argmax sets as well. The empty marking has thirteen maximizers, including 4633. Each of the eighty nonempty markings has a **unique** maximizing full intercept. Their argmax union is
```
4256, 4286, 4633, 4663, 6364, 6394, 6947, 6977.
```
The counts of nonempty markings forcing each address in that order are 3,3,27,27,9,9,1,1. Every listed address is mandatory; the union also certifies the empty marking.

Reduce these eight addresses modulo 2145, then ask which of the [eight private owner groups](https://github.com/eliottcassidy2000/math/commit/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e) they meet. Only owner indices 4,5,6 (zero-based) are witnessed, at 6394,6977,4633 respectively. No phase detects two owners. Therefore five further addresses are mandatory and choosing one witness for each of the five other owners suffices, including all opposite conflicts. Every such owner gives fifteen reduced phases, each with seven full lifts, and the choice groups are disjoint. This gives the 105^5 banks.

One can also protect the *legality* responses against t lies and s erasures while leaving the latency measurements exact. If distinct legality phases are required and d=2t+s+1≤15, the minimum joint bank becomes **8d+5**. The eight mandatory latency addresses already furnish exactly three of the required 8d owner votes, with distinct reduced phases. Add d−1 votes for each of those three owners and d votes for each of the other five. The count is
```
[binom(14,d−1) 7^(d−1)]^3 [binom(15,d) 7^d]^5.
```
This does not say the observed latency maximum itself tolerates an erased mandatory reading; the unique maximizers explain why it cannot under this notion of certificate.

## Replay

First reconstruct the full latency argmax list by the root-bank calculation; then reconstruct the legality bit masks by the reduced-phase certificate. The exact note uses both clocks, so it does not fold either address before the correct test.
```js
const latency=(()=>{


const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015,mod=(a,p)=>(a%p+p)%p;
let marks=[];for(let e=0;e<256;e++)if(((e>>4)&(e&15))===0)marks.push((255^e)|(e<<8));
const roots=new Int32Array(W).fill(-1);
for(let j=1;j<=W;j++){const t=(((j*j)%W)**2+3*j)%W;if(roots[t]<0)roots[t]=j;}
const good=[];
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let I=0;for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(s+D[i])%p===0))I|=1<<i;
  if(P.some(p=>(s+N[i])%p===0))I|=1<<(8+i);
 }
 good.push([s,marks.flatMap((e,k)=>(e&I)===e?[k]:[])]);
}

const profile=new Int32Array(marks.length),where=marks.map(()=>[]);
for(let b=0;b<W;b++){
 const best=new Int32Array(marks.length).fill(W+1);
 for(const [s,owners] of good){const j=roots[mod(s-b,W)];if(j>0)for(const k of owners)if(j<best[k])best[k]=j;}
 for(let k=0;k<best.length;k++){const v=best[k];if(v>profile[k]){profile[k]=v;where[k]=[];}if(v===profile[k])where[k].push(b);}
}
return {where,marks:marks.map(x=>x>>8),profile:[...profile]};
})();
const masks=(()=>{

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");
const masks=[];
for(let b=0;b<2145;b++){
 const L=shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]);
 const ok=f=>L.some(m=>(m&f)===f);
 if(!legal.every(ok))throw Error("legal marking");
 const h=tests.reduce((x,f,i)=>ok(f)?x:x|1<<i,0), owners=h&255;
 if(owners&&(owners&(owners-1)))throw Error("two simultaneous owner conflicts");
 if(owners&& h!==(owners|1<<(8+((31-Math.clz32(owners))%4))))throw Error("paired conflict");
 masks.push(h);
}
const B=[86,88,92,94,146,148,152,154];
if(B.reduce((m,b)=>m|masks[b],0)!==4095||
 D.map((_,i)=>masks.filter(m=>m>>i&1).length).join()!=="15,15,15,15,15,15,15,15")
 throw Error("certificate");

return masks;
})();
const required=[...new Set(latency.where.slice(1).flat())].sort((a,b)=>a-b);
if(latency.where.slice(1).some(x=>x.length!==1) ||
   required.join()!=="4256,4286,4633,4663,6364,6394,6947,6977" ||
   latency.where[0].length!==13 || !latency.where[0].includes(4633))
 throw Error("argmax bank");
if(required.map(b=>masks[b%2145]&255).join()!=="0,0,64,0,0,16,0,32")
 throw Error("overlap bank");
console.log(required.map(b=>latency.where.slice(1).filter(x=>x[0]===b).length));
```

This gives a concrete cross-link to the [private-witness decision model](https://github.com/eliottcassidy2000/abstract-structures/commit/1c11d8eb9e4e43ef49e09b489340decbb23c1470). Legality has many physical lift choices. Latency's unique maxima lock the original addresses, and only some of those addresses can be reused for legality. The distinction matters before trying to use a short certificate at the real Gilbreath wall, which this wheel model does not establish.
