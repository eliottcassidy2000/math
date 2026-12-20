# All 48 classical wheel classes exclude prime powers on both covered rails

Use [Shannon's 48 odd CRT classes](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md), the two period-24 sheets modulo 2·5,592,405. For every positive k in these classes and every n≥0, **both** k·2^n−1 and |k−2^n| have at least two distinct prime divisors. This strengthens the ordinary Riesel and obstinate conclusions for this specific family. The additive absolute value includes the reversed inequality 2^n>k, and the multiplicative conclusion excludes powers of a prime, not merely primes.

The finite obstruction: if the covered term were a prime power, every named guard at that phase would have to be its prime base. It suffices to test the orbit of each named guard's positive powers modulo the same CRT carrier. On the additive rail check both signs, k−2^n≠±p^e. On the multiplicative rail check k·2^n−1≠p^e. The comparison is a complete period test, not a scan to a chosen cutoff. Equality to 0 or ±1 is separately excluded by the same check or by positivity; at n=0, k−1 is even, so also exclude equality with a power of two. For n≥1 both terms are odd. The first 48 classes' smallest positive member is 509203; no universal minimality claim follows.

Here cover completeness and the finite power tests run together. The distinct-residue cycle of powers of an odd guard starts at p modulo M; after the first multiply it remains divisible by p, while all its other components are units and iterate periodically. Both signs in the additive check matter. The unguarded plus rail k+2^n is deliberately absent.

```js
const P=[3,5,7,13,17,241],D=[2,4,3,12,8,24],M=P.reduce((a,b)=>a*b,1);
const mod=(x,p)=>(x%p+p)%p,inv=(a,p)=>{let t=1;while(a*t%p!==1)t++;return t;};
const crt=a=>a.reduce((s,v,i)=>{const q=P[i],m=M/q;return mod(s+v*m*inv(m%q,q),M);},0);
const U=new Set(),V=new Set(),Powers=P.map(p=>{const S=new Set();for(let x=p;!S.has(x);x=mod(x*p,M))S.add(x);return [...S];});
let audits=[0,0];
for(const R of [[0,1,0,7,3,23],[0,1,0,11,3,7]])for(let t=0;t<24;t++){
 const a=R.map((r,i)=>2**((r+t)%D[i])%P[i]),u=crt(a),v=crt(a.map((x,i)=>inv(x,P[i])));
 U.add(u);V.add(v);
 let x=1;
 for(let n=0;n<24;n++){
   if(!mod(u-1-x,M)||!mod(v-1-x,M)||[0,1,-1].some(y=>!mod(u-x-y,M)))throw Error("unit or dyadic exception");
   let g=0,h=0;
   for(let i=0;i<P.length;i++){
     const p=P[i];
     if(!mod(u-x,p)){
       g++;for(const y of Powers[i]){
         audits[0]++;if(!mod(u-x-y,M)||!mod(u-x+y,M))throw Error("signed power");
       }
     }
     if(!mod(v*x-1,p)){
       h++;for(const y of Powers[i]){
         audits[1]++;if(!mod(v*x-1-y,M))throw Error("multiplicative power");
       }
     }
   }
   if(!g||!h)throw Error("cover");
   x=mod(2*x,M);
 }
 if(x!==1)throw Error("period");
}
if(U.size!==48||V.size!==48||[...U].some(x=>!V.has(x))||
 Math.min(...[...U].map(x=>x%2?x:x+M))!==509203||
 audits.join()!=="359424,359424")throw Error([U.size,V.size,audits]);
```

The marked digit phases live in the finite residue wheel, as in the [tower and local symmetric-power comparison](https://github.com/eliottcassidy2000/math/blob/11c82b80b00cbb67470d0f79b0b6160ef996fdc6/research/heraclitus-riesel-obstinate-marked-tower-frobenius-phase.md). They give explicit divisors here, not a spectral or height estimate.
