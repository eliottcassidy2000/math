# The exact capped guard frontier for the 137-cell tape

For [Shannon's 137-cell cap-11 tape](https://github.com/eliottcassidy2000/math/commit/197c107448b263d6c25167931a71f0fd5cf8a89f), keep the small-prime phases fixed, the guard count at its minimum 27, and the cap at its minimum 547. The full search visits 897 nodes, with 42 packet completions and 40 distinct phase maps. The unique least-product bank also minimizes the least positive odd guarded starting representative. Its prime sum is 7557, the minimum (the sum need not be used as a proxy for the CRT objective). The fresh-prime product is
    
    982603382426941652166235682466323989297897008616090569299941489181

and the least odd guarded start is
    
    1562985589190493848382801282867887680109184962346342773247710652975017805962772149165453337267307784663160823797556100063

Its phase map is
```json
[[149,57],[151,96],[157,9],[163,6],[179,35],[181,173],[191,184],[199,115],[211,21],[229,95],[233,94],[241,23],[251,39],[263,4],[271,77],[281,77],[313,284],[373,49],[401,289],[419,60],[431,103],[433,402],[443,220],[479,268],[487,390],[491,274],[547,93]]
```

Replay the cited code with the following replacement of the base case of match:
```js
if(!R.size){
 if(sing===null){all.push(taken);return null}
 for(const p of single.get(sing))if(!used.has(p))
  all.push(taken.concat({p,q:sing%p,group:[sing]}));
 return null;
}
```
Initialize all=[] once per cap and return it. Since every recursion now returns null, both packet cases and all branches are exhausted. Deduplicate each result by the sorted list of (p,q) pairs. Compute fresh prime product and sum directly. For each CRT seed solve r≡q modulo every fixed and fresh p, with modulus M their product, and take (M−2r) mod 2M in [0,2M); this is the unique odd representative of x≡−2q mod p.

Compared to the [135-cell cap-419 bank](https://github.com/eliottcassidy2000/math/commit/49aebc81f0169c918c0c261e6a1e1a4a7a019d65), the 137-cell tape has a larger maximum prime (547 versus 419) but a much smaller minimum fresh-prime product (about 1.38414×10^62 versus 1.83635×10^71) and an earlier guarded representative (about 7.15916×10^119 versus 5.00428×10^128). Thus the cap worsens, while the aggregate magnitude needed for the composite fence improves. Unlike the eight-bank case this family has shared primes with different phases, so a joint density computation cannot treat all intersections as compatible. No claim is made about the minimum when the small phases or cap change, or whether the marked positions are prime at the first guarded start.

Archive roles: A000568 CRT speedup separates per-prime and aggregate budgets, the linked CRT distance separates a modulus from the first representative, and the Zeckendorf–Jacobsthal packet tiling uses named packets only as a search carrier (42 assignments, 40 physical phase maps).

## Actual-realization sieve at the first million representatives

The least seed has 120 digits (the exact printed integer above, approximately 7.15916×10^119). Its first marked position is divisible by 3187, so it is already composite. In fact each of the first 1,000,000 candidates in each of the 40 guard progressions has a composite marked value, detected by a prime at most 4000. The test uses the first positive odd representative x and period 2M, marking indices j in [0,1000000) for which x+2Mj+2h=0 mod p at some marked offset h. This is an unconditional finite exclusion for these 40 guarded progressions, not an exclusion of other phase choices or later terms in the same progressions.

Reproduce after the existing enumeration with this function (P is the primes <=4000; h is the half-offset array):
```js
function firstUnexcluded(x,M,h,P,K=1000000){
 const bad=new Uint8Array(K);
 for(const p of P){
  const b=BigInt(p), w=Number((2n*M)%b), v=Number(x%b);
  if(!w){if(h.some(i=>(v+2*i)%p===0))return -1;continue}
  let q=1;while(q*w%p!==1)q++;
  const U=new Set(h.map(i=>((-(v+2*i)*q)%p+p)%p));
  for(const r of U)for(let j=r;j<K;j+=p)bad[j]=1;
 }
 return bad.findIndex(x=>!x);
}
```
For each enumerated bank call with its exact CRT x,M and the same 141 marked offsets. Every result is -1. This is an indexed first-hit sieve, rather than treating one conditioned density as a primality certificate.
