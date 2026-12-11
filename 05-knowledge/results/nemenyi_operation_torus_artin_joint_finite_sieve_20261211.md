# The joint finite Artin sieve for rational 10 and the quaternion operation torus

**Proved for every fixed finite set S of odd primes.** Let ρ=((4+3i)/5)² be the phase of the (2,2) operation triangle. At a good prime p put ε=(−1|p), T=p−ε. Filter simultaneously for the full prime-2 part of the order of rational 10, the full prime-2 part allowed for ρ in the square subgroup of order T/2, and the maximal ℓ-parts of both orders for every ℓ∈S. The relative prime density of survivors is

    (1/4) ( ∏_(ℓ∈S) F_+(ℓ) + ∏_(ℓ∈S) F_−(ℓ) ),
    F_+(ℓ)=1−(2ℓ−1)/(ℓ²(ℓ−1)),
    F_−(ℓ)=1−2/(ℓ(ℓ−1)).

The two products are the split and nonsplit contributions. This extends the [explicit pair of cubic fields](nemenyi_operation_torus_artin_first_joint_cubic_filter_20261211.md), and the [torus-only finite sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797018157904479). The genuinely new point is independence of the two odd Kummer characters over the *same* cyclotomic base, although their **trigger conditions** depend on the same p. It is not a proof of [the pinned Artin density conjecture](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i), even for 10.

## The two valuations keep the two factors independent

Let m=∏_(ℓ∈S)ℓ, K=Q(i,ζ_m), F=K(√10). The √10 sign is independent of Gal(K/Q): K=Q(ζ_(4m)) and the quadratic conductor of Q(√10) is 40, which cannot divide 4m for m odd. For the conductor fact and cyclotomic character criterion see [the quadratic-character correction in Lenstra, Moree and Stevenhagen](https://arxiv.org/abs/1112.4816). In particular the base Galois group has the independent labels ε, p mod m, and (10|p). The common prime-2 filter is precisely (10|p)=−1 by the [clock quadratic read](nemenyi_operation_torus_artin_quadratic_and_quartic_obstructions_20261211.md).

In Q(i), at the two places over 5 the valuations of 10 are (1,1), while the valuations of ρ are (+2,−2) up to swapping, because `ρ=−((2−i)/(2+i))²`. The extensions of those places to F have ramification indices powers of two: the cyclotomic 5-factor is at most the degree-four ζ₅ part (m is squarefree); the other cyclotomic factors are unramified at 5, and adjoining √10 adds at most a quadratic ramification factor. If `10^a ρ^b` is an ℓth power in F for an odd ℓ|m, its valuations therefore imply

    a+2b ≡ a−2b ≡0 mod ℓ.

The coefficient determinant is −4, invertible at every tested ℓ, so a=b=0 mod ℓ. By Kummer theory over F (which contains ζ_m), adjoining an ℓth root of each quantity gives an independent C_ℓ×C_ℓ kernel. These extensions have pairwise coprime degrees as ℓ varies and are Galois over F, so the full kernel is their direct product. The composite field is Galois over Q as well: base automorphisms send 10 to itself and ρ to ρ^ε; the signed inverse, the roots of unity, and all conjugate chosen roots are inside.

## Why the two prime-order carriers are not a single Bernoulli test

Fix a base Frobenius. Uniform lifts over its kernel give independent exponents k,b modulo ℓ in the actions

    ρ^(1/ℓ) → ζ_ℓ^k (ρ^(1/ℓ))^ε,
    10^(1/ℓ) → ζ_ℓ^b 10^(1/ℓ).

For a prime unramified and away from the finitely many bad denominators, reducing these equations gives `ρ^((p−ε)/ℓ)=ζ_ℓ^k` when p≡ε mod ℓ, and `10^((p−1)/ℓ)=ζ_ℓ^b` when p≡1 mod ℓ. Only in those respective trigger classes is the ℓ-test needed. Passing then means that the relevant exponent is nonzero. These pass conditions are conjugacy-stable (equivalently, they are tests on the two finite group orders).

- If ε=+1 the triggers coincide on one of ℓ−1 residue classes. In that class both independent tests are paid, with probability (1−1/ℓ)². Averaging gives F_+(ℓ).
- If ε=−1 the triggers are distinct, at +1 and −1; each costs 1/ℓ only in its respective class. Averaging gives F_−(ℓ).

For each ε, CRT separates the base residue classes across ℓ and the Kummer product separates the lift exponents. [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) counts the resulting finite conditions; each ε has prior mass 1/2 and the required √10 sign selects half independently. This gives the two products and the factor 1/4. For S={3} it specializes to (13/18+2/3)/4=25/72, the independently derived cubic value.

Every full simultaneous primitive-order prime passes all these finite restrictions, so the limit of the two products gives an upper-density bound for the full problem. A positive product alone is not a lower bound: exclusions at odd ℓ growing with p are not controlled.

## Replay

Directly check the relevant local powers at 5,130 good primes below 50,000, keeping the two carrier types separate. The filters add 3,5,7,11 in that order. This is arithmetic replay, not a substitute for the finite-density proof.

```js
const mod=(x,p)=>(x%p+p)%p;
function mul([a,b],[c,d],p){return [mod(a*c-b*d,p),mod(a*d+b*c,p)]}
function pow(x,m,p){let y=[1,0];for(;m;m>>=1,x=mul(x,x,p))if(m&1)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p%2===1}
const divisors=[3,5,7,11],counts=Array.from({length:5},()=>[0,0]),total=[0,0];
for(let p=7;p<50000;p+=2)if(prime(p)){
 const split=+(p%4!==1),N=p+(split?1:-1),inv=pow([5,0],p-2,p)[0],z=mul([4,3],[inv,0],p);
 total[split]++;
 if(one(pow([10,0],(p-1)/2,p)))continue;
 counts[0][split]++;
 for(let j=0;j<divisors.length;j++){
  const l=divisors[j];
  if((N%l===0&&one(pow(z,N/l,p)))||((p-1)%l===0&&one(pow([10,0],(p-1)/l,p))))break;
  counts[j+1][split]++;
 }
}
console.log({total,counts});
```
