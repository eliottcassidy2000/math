# A second divisor companion reads 2p+1 instead of p+1

The [divisor companion family](https://github.com/eliottcassidy2000/math/commit/41420dddbd49be3e805914fbed171dd1daf2f1c2) fixes the largest denominator to p times the first. Fixing it to twice that gives a different family, with a different quadratic blind core. On p≡1 mod 840 the two explicit families together miss at most O(X/log²X) primes up to X. This is not a claim that every input is covered.

## General identity and the second family

For an integer c≥1 and a divisor r of cp+1 with r≡−1 mod 4c, put d=(cp+1)/r. Then
```
m=(d+1)/c,
x=d(r+1)/(4c)=(p+m)/4,
y=cp x,
z=p(r+1)/4=cp x/d.
```
All entries are positive integers, m≡3 mod 4, and x<z≤y. Indeed d≡−(cp+1)≡3c−1 modulo 4c and r≥4c−1≥3, so d<cp; the identity after subtracting 1/x+1/y is 1/z=d/(cp x). Distinct r give distinct first denominators for a fixed c. Distinct c give distinct ordered triples even if a first denominator coincides, since y is the largest and y/(p x)=c. For c=1 this is precisely the previous companion family expressed using the divisor r of p+1 (r itself odd). For c=2, take all divisors r≡7 mod 8 of M=2p+1. On p≡1 mod 8 this accounts for **every** ordered triple with largest denominator 2p x: put d₀=8x−2p−1, so d₀ is odd and divides 2p x. If p does not divide d₀, then d₀ divides x and the displayed parametrization follows. If p divides d₀, write d₀=p d₁; then z=2x/d₁≥x forces d₁≤2. Oddness gives d₁=1, which would make 8x=3p+1 impossible for p≡1 mod 8. (This last branch does occur for p≡5 mod 8, outside the stated classification.)

At p=9241 the p+1 family is empty but the new family gives the exact decomposition
```
4/9241 = 1/2318 + 1/702316 + 1/42841276
```
from r=303 dividing 18483. Conversely p=4201 is handled by the old family but not the new one. Both are in the hard progression.

## An exact count and a different missing character

Since M≡3 mod 8, let χ be the quadratic character (−2/·) on odd residues. Exactly the residues 5 and 7 have χ=−1. The number of divisors r≡7 mod 8 is
```
B(M) = ( τ(M) − sum_(r|M) χ(r) )/4.
```
Proof: the indicator of residue 7 in the four-element group modulo 8 is (1−χ₋₁+χ₂−χ)/4. The divisor sums of χ₋₁ and χ₂ vanish by pairing a divisor with its complementary divisor, since both characters take value −1 at M. Thus the new family is empty exactly when all factors of M are 1 or 3 modulo 8. Indeed a prime factor 7 works directly. A factor 5 works together with a factor 3 if there is no factor 7: since the product is 3 modulo 8, the class 3 must be present in that case. The converse is immediate from the subgroup {1,3}. When there is a negative factor, the factor residues span all four classes (their span contains 3 and at least one of 5,7), and so at least 2^(ω(M)−2) squarefree divisors have the target residue. If some negative factor has odd valuation, the signed divisor sum vanishes and the count is exactly τ(M)/4.

The first family instead misses exactly when all factors of (p+1)/2 are 1 modulo 4. Thus both misses (and input primality) forbid, at each odd sieving prime ℓ outside the fixed progression, the classes
```
0 always;  −1 if ℓ≡3 mod 4;  −1/2 if ℓ≡5 or 7 mod 8.
```
These are distinct where used. Their mean number over the four reduced classes of ℓ modulo 8 is 2. By [Mertens in fixed progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) the Euler sieve product is of order (log z)^(-2). Apply the [upper-bound sieve](https://ford126.web.illinois.edu/sieve2023.pdf) to the fixed progression with z a sufficiently small power of X, using the exact CRT count for a specified tuple of forbidden classes, and discard prime inputs at most z. This gives O(X/log²X) simultaneous misses. It upgrades the one-character density-one observation to a two-character quantitative bound for these explicit divisor families, not a best unrestricted exceptional-set bound.

The finite replay checks both formulas on each hard-class prime up to one million. Both misses really occur, already at p=2521, which has other Erdős–Straus decompositions. The archive [two-exit sign model](https://github.com/eliottcassidy2000/math/commit/c5a4d938a0a1bdd7eff0e2351aa6820fa627f95c) suggests the same lesson here: keep the character and the linear form it reads; a positive guess in one cannot replace a missing class in the other.

```js
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const fs=p=>{const a=[];for(let d=2;d*d<=p;d++)while(p%d===0){a.push(d);p/=d;}if(p>1)a.push(p);return a;};
const ds=n=>{let D=[1];for(const a of fs(n))D=[...new Set([...D,...D.map(v=>a*v)])];return D.sort((a,b)=>a-b);};
const fam=(p,c)=>ds(c*p+1).filter(r=>r%(4*c)===4*c-1).map(r=>{const d=(c*p+1)/r,x=d*(r+1)/(4*c);return [r,(d+1)/c,x,c*p*x,p*(r+1)/4];});
const cases={}, count=[0,0,0,0];
for(let p=841;p<=1000000;p+=840)if(prime(p)){
 const A=fam(p,1),B=fam(p,2),k=2*Number(A.length>0)+Number(B.length>0);
 cases[k]??={p,A,B,cp:fs(p+1),cq:fs(2*p+1)};count[k]++;
 for(const [r,m,a,b,c] of [...A,...B]){
  const X=BigInt(a),Y=BigInt(b),Z=BigInt(c);if(4n*X*Y*Z!==BigInt(p)*(X*Y+X*Z+Y*Z)||a>=c||c>b||m!==4*a-p)throw Error(p);
 }
}
if(String(count)!=='157,81,96,61'||[0,1,2,3].map(k=>cases[k].p).join()!=='2521,9241,4201,7561')throw Error('panel');
console.log({count,cases});
```
