# Anchored Gilbreath moment aliases can retain any finite true prime prefix

The [fixed-wheel anchored construction](https://github.com/eliottcassidy2000/math/blob/21ce7cd920ed9fb851fcd8f351d773efee76acfe/research/gilbreath-anchored-moment-alias-survives-any-fixed-wheel.md) starts at 2,3 and may skip 5. Here **any prescribed finite initial segment of consecutive primes can be retained**, including the entire wheel. Both synthetic extensions still match every prescribed finite list of indexed gap moments, match pointwise modulo any prescribed integer M, and avoid zero at each specified wheel prime after the preserved prefix. At every sufficiently large dyadic depth one apex is exactly 1 and the other is odd and larger. The mechanism uses a finite-support cap-two argument, keeping the [staircase survival mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separate from the mere Rule-90 address.

## A pulse cools the entire frozen left side

Let D take successive absolute differences. Keep the first j prime labels, starting at 2, with j≥2. Append a large odd label r with r≡−1 on the wheel, possible by CRT; wheel primes are odd, with parity handled separately. This fixes the initial j gaps (including the jump from the last preserved prime to r). Starting at gap index j, use an arithmetic ramp
```
a_i = C(i−j+1) + 2·1_(i=j),    i≥j.
```
Choose C even, >2, and divisible by the wheel. Then at row 2 the baseline has finite support, with rightmost nonzero cell exactly 2 at column j. Under D, extending by zeros to the right, a finite-support sequence with rightmost nonzero value 2 **eventually stays in [0,2] everywhere**. To prove it, proceed from right to left. Once the right neighbor is bounded by 2, an entry above 2 can only decrease and drops by at least one whenever the neighbor is nonzero. No coordinate at or left of j can have an eventually identically zero trajectory, because that would force the coordinate to its right also eventually identically zero, contradicting the persistent 2 at j. Thus the higher entry eventually reaches the invariant interval. The first gap from 2 is odd and all others are even, so the baseline apex is odd at every depth and exactly 1 after cooling.

## The late edit bypasses that cooling certificate

Let n be a large power of two and take c as the coefficient list of x^(n−m)(x−1)^m, where m≥1 is chosen above the largest indexed moment to hide. Set b=a+δc. Choose δ positive, even, divisible by M and by the wheel product, and strictly larger than 2^(m+j+1)+1. Choose C as above, also large enough that all first differences of the ramp perturbed by δc stay positive (C>2δ·max|c_i|+2 suffices). These choices are fixed independently of n. Then all gaps are positive at sufficiently large n, and the vanished moments of c through m−1 give the claimed agreement. Every baseline label after r is r+2 modulo the wheel, and the edit leaves those residues unchanged.

Compare D^t b with δD^t c. At t=2 they agree at every column >j, because there the baseline ramp is exactly arithmetic and the first fold has fixed sign. Consequently they agree at those columns at all later rows. At t=n−m−j the left columns 0,…,j have not been affected **except possibly the last one**; to avoid that boundary, use t0=n−m−j−1. At row t0, all proxy values in columns 0,…,j are zero and every actual value there is a cooled baseline value at most 2. At each further fold the maximum absolute discrepancy can at most double. Using t0 more conservatively gives a bound 2^(m+j+2), but the error bound 2^(m+j+1) also follows by using the improved exact column j described below.

**Exact column j.** At row 2 it can differ from the proxy by at most 2: the only baseline irregular term in its cone is the +2 pulse at i=j, and its first-step sign remains positive. Its right neighbor is exact forever, so the discrepancy at j never exceeds 2. Thus at t=n−m−j, columns <j are still unedited, column j has error ≤2, and all columns to its right are exact. The final error is at most 2^(m+j+1). By Rule 90 at dyadic depth n, the proxy c has apex parity c0+c_n=1 and hence integer apex at least one. Therefore the modified apex is at least δ−2^(m+j+1)>1, and remains odd from the original gap parity.

The tail after the frozen prefix can also be made admissible outside the specified wheel. Enlarge the wheel in the construction to include all odd primes ≤2m+3. The quadratic baseline labels after r occupy at most (p+1)/2 classes at any odd p; include r and the ≤m labels changed by the cumulative edit. For p>2m+3 these cannot fill all p classes. This is a claim about the new tail, not about admissibility of an arbitrarily long true prime prefix including the small prime exceptions.

## Exact replay

Keep the first eight primes through 19, then append the prime 2309 (not the next prime). Use wheel 3,5,7,11, m=2, M=8, δ=9240 and C=73920. The exact apices at depths 2048 and 4096 are 1 and 9225.

```js
const prefix=[2,3,5,7,11,13,17,19], r=2309, j=prefix.length;
const wheel=[3,5,7,11], m=2, M=8, delta=9240, C=73920;
function apex(x){for(let k=x.length-1;k>0;k--)for(let i=0;i<k;i++)
 x[i]=Math.abs(x[i+1]-x[i]);return x[0];}
for(const n of [2048,4096]){
 const L=[...prefix,r], a=L.slice(1).map((x,i)=>x-L[i]);
 for(let i=j;i<=n;i++)a.push(C*(i-j+1)+(i===j?2:0));
 const b=a.slice();[1,-2,1].forEach((x,i)=>{b[n-m+i]+=delta*x;});
 for(let k=0;k<m;k++)if(a.reduce((s,x,i)=>s+(b[i]-x)*i**k,0))throw Error("moments");
 for(const G of [a,b]){let ell=2;for(let i=0;i<G.length;i++){
  if(G[i]<=0||(b[i]-a[i])%M)throw Error("gap");
  ell+=G[i];
  if(i>=j-1 && wheel.some(p=>ell%p===0))throw Error("wheel");
 }}
 if(apex(a)!==1||apex(b)!==9225)throw Error("apex");
}
```

An arbitrary but fixed finite prefix plus any fixed wheel and any finite list of gap moments still cannot replace control of the continuation. The tails here are not claimed prime or consecutive; this does not decide Gilbreath.
