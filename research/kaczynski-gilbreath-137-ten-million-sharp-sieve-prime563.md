# The 137-cell tape: exact finite sieve cutoff 563 through ten million representatives per bank

Extends [Euler's finite 4000-prime sieve](https://github.com/eliottcassidy2000/math/commit/2a20534d41ca511e565bd16f74833ecec95dbaa7) and [the exact nine-group 40-bank registry](https://github.com/eliottcassidy2000/math/commit/b3d13d4e9430f3b13e2040ea30bd27b81c07ea3c). The full input is the 141 marked half-offsets from [Shannon's 137 tape](https://github.com/eliottcassidy2000/math/commit/197c107448b263d6c25167931a71f0fd5cf8a89f), and the 40 cap-547 canonical guard maps.

For each bank, let x be its first positive odd guarded representative and M its total odd CRT modulus. A start is x+2Mj with j>=0. Sweep primes in ascending order, retaining exactly indices j for which all 141 marked values avoid zero modulo every swept prime. All j in [0,1,000,000) for all 40 banks fail by **prime 461**, which is sharp: three banks still have one survivor after 457. Extending to [0,10,000,000) for each of the 40 banks, all **400 million indexed candidates** fail by **prime 563**, also sharp: exactly one bank has remaining index 3,934,271 after 557, eliminated at 563. These are finite unconditional exclusion results, not a proof that eventual prime realizations do not exist.

Histograms of first prime cutoff at which the respective bank has no survivor:
    K=1,000,000: {"347":1,"349":3,"353":3,"359":6,"367":6,"373":1,"379":4,"383":4,"389":4,"397":2,"401":2,"439":1,"461":3}
    K=10,000,000: {"389":9,"397":3,"401":3,"409":5,"421":1,"431":1,"439":5,"443":1,"457":2,"461":5,"463":3,"503":1,"563":1}.
The first remaining possible start among all these progressions after the excluded prefixes is at least
    13861707242417749355570283114583994222245286381974298015830400566376584713626358630670172522912682638314803276673163961756349763
(a 128-digit integer). Specifically this is the smallest x+2M·10^7 across the 40 banks. No claim is made that this particular start is prime or that any other phase maps are excluded.

## Replay

The following uses the exact listed groups from the density proof (each alts nonnull group expands to the base plus one alternate), the fixed small phases, and the cumulative gaps off from Shannon. It compacts the survivor indices rather than marking repeated already-dead slots. All large arithmetic is only the CRT and reduction of its coefficients mod p; the index sieve uses exact integers.

```js
const primes=[];
for(let p=2;p<=563;p++){let ok=true;for(let q=2;q*q<=p;q++)if(p%q===0){ok=false;break}if(ok)primes.push(p)}
function crt(m){let r=0n,M=1n;for(let[p,q]of fixed.concat(m)){let P=BigInt(p),Q=BigInt(q);let d=(Q-r%P+P)%P,inv=0n;for(let i=1n;i<P;i++)if(M%P*i%P===1n){inv=i;break}r+=M*(d*inv%P);M*=P}return{start:(M-2n*r+2n*M)%(2n*M),M}}
function cutoff(m,K){
 let {start,M}=crt(m),alive=new Int32Array(K);for(let i=0;i<K;i++)alive[i]=i;
 let n=K,prev=null;
 for(let p of primes){
  let P=BigInt(p),w=Number(2n*M%P),v=Number(start%P);
  if(!w){if(off.some(h=>(v+2*h)%p===0))throw Error("bad guard");continue}
  let a=new Uint8Array(p).fill(1),inv=1;while(inv*w%p!==1)inv++;
  for(let h of off)a[((-(v+2*h)*inv)%p+p)%p]=0;
  let k=0;for(let i=0;i<n;i++)if(a[alive[i]%p])alive[k++]=alive[i];
  if(!k)return {p,prev,n,last:Array.from(alive.subarray(0,n))};
  n=k;prev=p;
 }
 return {unexcluded:n}
}
let maps=groups.flatMap(g=>g.alts?g.alts.map(x=>g.base.concat([x])):[g.base]);
for(let K of [1000000,10000000]){
 let rows=maps.map(m=>cutoff(m,K)),max=Math.max(...rows.map(r=>r.p));
 if(max!==(K===1000000?461:563))throw Error("cutoff");
 console.log(K,max,rows.filter(r=>r.p===max));
}
```

For a consistency check, the finite CRT expectation of the total number surviving the first million at cutoff 461 across all banks is about 0.6548 (sum of each bank's local wheel density times 1,000,000). It is not a proof of exclusion; the explicit compacted indices give the exact result. Neither this expectation nor the finite sieve should be confused with actual prime density.
