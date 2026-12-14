# A triangular tent keeps the two-toll obstruction at both ribs

The [unconditional two-toll bound](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md) gives a loss of at least 2m at a sufficiently deep hot rib on a maximal residue run if it never reflects. A [one-sided finite-wheel model](https://github.com/eliottcassidy2000/math/blob/d1e6afd4add446a0fdbe8af0cb4b4f5d1ff298e2/research/weil_gilbreath_two_toll_sharp_on_every_finite_prime_wheel_20261214.md) explains why a third toll needs more than a fixed sieve. The following strengthens that limitation: **both ribs can pay exactly 2m, across an arbitrarily long family of templates admissible at every prime, while the modulus and both exterior gaps stay fixed.** The exact consecutive-prime realization is conditional on Dickson. The admissibility is unconditional.

Fix integers H≥1 and S≥0. There are fixed odd squarefree m, a reduced phase a mod 2m, and B>2m+H such that for every integer K≥2 the following half-gap word is a globally admissible consecutive-prime template:
```
B | m(1,2,…,K−1,K,K−1,…,2,1) | B+S.
```
All its 2K inner prime slots have phase a (the outside slots do not). The inside word has first difference identically m and second difference identically zero. Each named rib therefore subtracts m, then m, then zero through the first meeting; both remain above H, both lose exactly 2m, and the first seam is S. In particular, increasing depth leaves both starting exterior gaps unchanged. Constant inside gaps can realize an arbitrary seam too [conditionally](https://github.com/eliottcassidy2000/math/blob/754bfcff769d223f46749cf34be32b746c7f4a5a/research/gilbreath_hot_ribs_first_seam_residues_and_cancellation_20261214.md), but cease to be admissible at an unused prime when the run gets long. The tent avoids this while attaining the second toll exactly.

## Simultaneous quadratic admissibility

Choose m to contain all odd primes up to max(13,2H+1), and a distinct larger prime ℓ. As in the isolated phase, set a odd, a≡1 at all the small primes and a≡2 mod ℓ. Then a±2j for 1≤j≤H is nonunit (the only exception to the small-prime argument, j corresponding to a−2, is covered by ℓ). Choose B modulo each odd prime dividing m so that a−2B and a+2(B+S) are units. Also enforce B and B+S nonzero mod ℓ so both exterior slots differ from a. At each small prime at most two residues are excluded; at ℓ at most four. Increase B by a large multiple of m. These choices depend only on H and S.

The normalized sum of all inside gaps is K². Since 2T_j=j(j+1), the translations of the inner prime slots from the first one, n, belong to two quadratic packets:
```
n + m j(j+1),
n + 2m K² − m j(j+1).
```
Their union for 0≤j≤K covers the desired slots; allowing all j mod p only makes the admissibility check stronger. At an odd prime p not dividing m, set x=n/m in F_p. Both packets avoid zero for every j if the two discriminants
```
d₊ = 1−4x,          d₋ = 1+4x+8K²
```
are both nonsquares (nonzero). Their sum is c=2+8K². For c≠0 the number of ordered nonsquare pairs with sum c is
```
(p−2+2χ(c)−χ(−1))/4.
```
Indeed expand the two nonsquare indicators away from 0 and c. The two linear character sums there are −χ(c); the cross sum is −χ(−1), by the quadratic character sum for a nonsingular quadratic (or by counting y²=u(c−u) using a split norm equation). For c=0, occurrence requires −1 to be a square because 1+4K²=0, and then the count is (p−1)/2. In either case p≥17 supplies at least three allowed x. The two extra outside prime forms, n−2B and n+2mK²+2(B+S), exclude at most two x. Thus an admissible translate survives at every p, with no change to a,m or B as K grows.

For fixed K, force any unwanted integer position in the total finite span to be composite by imposing a Chinese-remainder congruence at a different auxiliary prime larger than the span. It kills no wanted shift. The wanted linear forms remain admissible: modulus primes have been checked and at all other primes their slopes are invertible, so the preceding local test still applies. Dickson’s conjecture in the [form stated in Maynard’s introduction](https://arxiv.org/abs/1405.2593) then supplies infinitely many translates with all wanted primes and no unwanted ones between them. Without Dickson this is an admissible model, not a proof of occurrence on the prime tape or about the leading wall.

The [integer figurate grid](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_triangular_grid_zero_seed_residual_gilbreath_20261213.md) now supplies the prime-position polynomial exactly, rather than merely suggesting a picture. The exceptional mark is a *pair* of discriminants with fixed sum; checking each one separately would discard the compatibility that makes a common translate possible. Replay checks 6,297 modulus/ramp combinations and the physical fold through K=48.

```js
function audit(){
 const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0);
 const mod=(a,p)=>(a%p+p)%p;
 let total=0,min=Infinity;
 for(let p=17;p<=257;p++)if(prime(p)){
  const QR=new Set(Array.from({length:p},(_,i)=>i*i%p));
  for(let k=0;k<p;k++){
   let n=0;const c=mod(2+8*k*k,p);
   for(let x=0;x<p;x++)if(!QR.has(x)&&!QR.has(mod(c-x,p)))n++;
   if(n<3)throw Error('too few translates');
   min=Math.min(min,n);total++;
  }
 }
 for(let K=1;K<=48;K++){
  const interior=Array.from({length:2*K-1},(_,i)=>Math.min(i+1,2*K-1-i));
  if(interior.reduce((a,b)=>a+b)!==K*K)throw Error('not square');
  for(const S of [0,1,17]){
   const m=105,B=2*m+101;
   let row=[B,...interior.map(x=>m*x),B+S],L=0,R=0;
   for(let t=0;row.length>2;t++){
    const l=row[0],r=row.at(-1);
    row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
    L+=l-row[0];R+=r-row.at(-1);
    if(row[0]<100||row.at(-1)<100)throw Error('cooled too early');
   }
   if(L!==Math.min(2,2*K-1)*m||L!==R||Math.abs(row[0]-row[1])!==S)throw Error('bad fold');
  }
 }
 return {total,min};
}
const r=audit();if(r.total!==6297||r.min!==3)throw Error('wrong census');
```
