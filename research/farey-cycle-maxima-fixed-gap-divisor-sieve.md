# A divisor sieve for the gap in a descending Farey fork

Continue [Littlewood's quartic maximum-ray test](littlewood-hexagonal-farey-cycle-maxima-quartic-cutoff.md) for cycles in the hexagonal Farey square-sum graph. With a local maximum norm A and two smaller neighbor norms B,C, write A+B=k² and A+C=l² with k≤l even, neither divisible by 3. The test is H²=12k²l²−4k⁴−4l⁴−15 and A=(k²+l²+H)/5 with H>0. Here is a complementary cutoff, on **gap rather than height**.

If d=l−k, then
```
 H²=(2kl−4d²)²−(20d⁴+15).
```
Since l<2k in Littlewood's reduction, 2kl−4d²>0. Let W=2kl−4d²−H and V=2kl−4d²+H. Then
```
   WV=20d⁴+15,       0<W<V,
   (k+l)²=9d²+W+V,  A=d²+V/5.
```
In particular **the larger divisor**, not the smaller, must carry the unique factor 5. This converts every fixed gap into a finite divisor list, uniformly over all heights. Conversely, such a divisor pair produces a candidate when 9d²+W+V=Z² and k=(Z−d)/2,l=(Z+d)/2 pass the even/mod-3 test. Check 0<B=k²−A≤C=l²−A<A to realize the marked fork, using Littlewood's determinant-3 lattice reduction. Every realized pair also obeys kl≤5d⁴+2d²+4 since W+V≤WV+1.

The case d=0 has the unique solution k=l=2, A=3: factoring (2k²−H)(2k²+H)=15 leaves pairs (1,15) and (3,5), and the latter requires k²=2. There are **no positive gaps d≤2048**, even before testing B and C after the parity filters. Thus any noncentral simple cycle, at any height, has at its maximum one incident square root at least **2050** larger than the other. This is not a proof that such a cycle exists or does not exist. It complements the norm 10,000,000 exclusion by eliminating narrow forks without any upper bound on the ambient circle.

A small additional prime-side filter: if q≠3 is a prime divisor of 4d⁴+3, then q≡1 mod 3 by the quadratic residue (−3/q)=1; the factor is odd and not divisible by 5. If 3|d, the single factor 3 must lie in V, not W. Otherwise Z²≡2 mod 3 because W≡0, V/5≡1 and 5≡2 mod 3. This labels the two factors differently even when a total divisor census would identify them.

## Replay

```js
const D=2048, Nmax=20*D**4+15, Q=Math.floor(Math.sqrt(Nmax));
const mark=new Uint8Array(Q+1), primes=[];
for(let p=2;p<=Q;p++)if(!mark[p]){
  primes.push(p);
  if(p*p<=Q)for(let t=p*p;t<=Q;t+=p)mark[t]=1;
}
let tests=0,passes=0;
for(let d=2;d<=D;d+=2){
  const N=20*d**4+15;
  let n=N,ds=[1];
  for(const p of primes){
    if(p*p>n)break;
    if(n%p)continue;
    const old=ds.slice();let power=1;
    while(n%p===0){n/=p;power*=p;for(const a of old)ds.push(a*power);}
  }
  if(n>1)ds=ds.concat(ds.map(w=>w*n));
  for(const W of ds){
    if(2*W>N || W%5===0)continue;
    const V=N/W;
    if(W>=V)continue;
    tests++;
    const zz=9*d*d+W+V,Z=Math.round(Math.sqrt(zz));
    if(Z*Z!==zz||Z<=d)continue;
    const k=(Z-d)/2,l=(Z+d)/2;
    if(k%2||l%2||k%3===0||l%3===0)continue;
    passes++;
  }
}
if(tests!==6473||passes!==0)throw Error(tests+","+passes);
```
All actual integer values in this replay, including comparison squares after the early 2W>N guard, stay within the exact binary64 range. The replay deliberately does not use the extra mod-3 divisor filter.

Archive parallels: [quadratic versus cubic lifts at Beal Pell nodes](https://github.com/eliottcassidy2000/math/commit/164b26cb99e00c335646fde07336f9c35be0e2ba), [reciprocal Skolem discriminant splitting](https://github.com/eliottcassidy2000/math/commit/356757a203530e2f253cc3c3342508ab509559a0), and [cyclotomic trace banks for Moore support cycles](https://github.com/eliottcassidy2000/math/commit/1148b8749e7e2dcd7b865ef4a60bb71571e4aef3).
