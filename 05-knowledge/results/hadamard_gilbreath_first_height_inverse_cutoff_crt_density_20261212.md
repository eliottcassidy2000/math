# Read the first Gilbreath height drop directly from modular inverses

For half-gap cap K divisible by three, [Nemenyi's maximum-ancestor theorem](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09) says a positive-depth height K−1 in the residue model has word K^a 1 K^b, with a&b=0 and depth a+b. That reduced the search to two flanks. The following removes the search altogether: for each modulus the sieve depends only on the total depth, not on the cut (a,b).

Let q be the first odd prime not dividing K, m=q−2 and M=2^(1+floor(log₂ m))−1. Define
  tau(p,1)=p−3,
  tau(p,t)=2p−t−2 for 2≤t≤p−1.
Then the last depth where K−1 is possible is exactly

  min( M, min over odd primes p⊬K with p≤M+2 of tau(p,K⁻¹ modulo p) ).

The formula has no split-dependent or recursive term. It also constructs a witness at every positive depth d up to this last depth.

## The circular sieve collapses to a total

A prime p|K sees only two residues. For p⊬K divide the raw half-offsets by K and translate to write the marked union as [−a,0] ∪ [t,t+b], with t=K⁻¹ a nonzero residue. Since q constrains a,b≤q−2≤p−2, the complement of the first interval is the proper interval [1,p−a−1], and the second interval leaves at least one hole regardless of its start.

For t=1 the second interval covers that complement precisely when a+b≥p−2. For t≥2 it must wrap around through zero to cover residue one. If it starts within the complement it leaves a hole there (its length is at most p−1), so to cover the full complement it has to start past the complement and wrap as far as p−a−1. This says t+b≥2p−a−1, or a+b≥2p−t−1. This proves the local cutoff tau.

The attainable no-carry sums are exactly [0,M]. For d≤m use (a,b)=(d,0). Otherwise take a to be the highest power of two at most m and b=d−a; b is less than a and at most m. In both cases a&b=0. Thus the local modular cutoffs intersect as a single interval. All larger primes have more classes than marked sites.

## Every possible last depth, and its exact density

At fixed first missing prime q, over caps K divisible by all odd primes below q and not divisible by q:

- If q−1 is a power of two, the possible last depths are q−3 and q−2.
- Otherwise the exact spectrum is {q−3} ∪ [q−1,M]; **q−2 is the unique internal gap**. Each value is attained on an infinite progression.

For the second claim the q-cut gives q−3 or q−1,…,2q−4. A larger prime cannot give q−2, since its minimum cutoff is p−3≥q−1. To attain any available value, set all other relevant primes to divide K and choose its inverse at q. In the first claim M=q−2 and choosing t_q≠1 reaches M. This is the precise Fermat-prime signature.

There is also an exact CRT product for the conditional tail density among caps with this first missing prime. For 0≤d≤M, put f_p(d)=0 if d≤p−3 and f_p(d)=1+max(0,d−p+1) otherwise. This counts forbidden nonzero inverse residues; the zero residue is a legal way for a later prime to divide K. Then
  Pr(last depth≥d | first missing prime q)
  = [1−f_q(d)/(q−1)] · product_(q<p≤d+2) [1−f_p(d)/p].
Subtract adjacent tails for the point masses. The formula produces the previously enumerated histograms directly.

This is a theorem in the residue model. Validity for actual prime windows is a necessary-bound application (with the usual finite exceptions for primes used as sieve moduli), not a claim every admissible cap word occurs in primes.

## Exact replay


```js
function primes(n){let P=[];for(let p=2;p<=n;p++)if(P.every(q=>p%q))P.push(p);return P}
const tau=(p,t)=>t===1?p-3:2*p-t-2;
for(const p of primes(53).filter(p=>p>2))for(let t=1;t<p;t++)for(let a=0;a<=p-2;a++)for(let b=0;b<=p-2;b++){
 const S=new Set();for(let j=-a;j<=0;j++)S.add((j+p)%p);for(let j=0;j<=b;j++)S.add((t+j)%p);
 if((S.size<p)!==(a+b<=tau(p,t)))throw Error([p,t,a,b]);
}
for(const q of [5,7,11,13,17]){
 const M=2**(Math.floor(Math.log2(q-2))+1)-1,P=primes(M+2).filter(p=>p>=q);
 const tail=d=>d>M?0:P.reduce((z,p)=>{
  const f=d<=p-3?0:1+Math.max(0,d-p+1);return z*(p-Number(p===q)-f);
 },1);
 const h={};for(let d=0;d<=M;d++){const z=tail(d)-tail(d+1);if(z)h[d]=z;}
 console.log(q,h);
}
```
