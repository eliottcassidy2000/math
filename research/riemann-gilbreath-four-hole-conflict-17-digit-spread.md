# A 17-digit spread for the five-A four-hole conflict

The [unchanged-tape four-hole construction](riemann-gilbreath-four-hole-conflict-five-original-tapes.md) holds already at starts M(0,959,3609,6015,7052), M=37#=7420738134810. The spread is 52,331,045,326,680,120, a constructive bound, not a claimed minimum. In blocks two through five select local offset 190. The original shifts at 71 are merely permuted; testing the remaining primes shows the *full* augmented tuple admissible everywhere except at 71.

With A and P from the prior note, the following is the complete check:
```js
const M=7420738134810n,H=[0n,959n,3609n,6015n,7052n].map(x=>x*M);
for(const p of P){
 const q=BigInt(p),sh=H.map(o=>Number(o%q));
 const all=sh.flatMap((o,i)=>i?A.concat(190).map(x=>(x+o)%p):A.map(x=>x%p));
 if((new Set(all).size===p)!==(p===71))throw Error(p);
 if(p===71){
  const marked=new Set(sh.flatMap(o=>A.map(x=>(x+o)%p)));
  const added=new Set(sh.slice(1).map(o=>(190+o)%p));
  if(marked.size!==67||added.size!==4||[...added].some(x=>marked.has(x)))throw Error("minimality");
 }
}
```
There are 239 sites, so no larger prime needs a test. This is a residue certificate, not a prime occurrence.
