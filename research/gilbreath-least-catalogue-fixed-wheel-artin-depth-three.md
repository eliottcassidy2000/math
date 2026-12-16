# The smallest scale making every length of the least Gilbreath catalogue admissible

Take the [coordinatewise least all-up catalogue with a spare label](https://github.com/eliottcassidy2000/math/blob/131c5294a175644c33c5a81b112937325e50cd23/research/gilbreath-exact-deletion-proof-diameter-at-every-depth.md) at a fixed depth d, continued indefinitely by its affine tail. A prime is bad if the catalogue covers every residue modulo it. Scaling by a positive integer M cures exactly the bad primes dividing M. Thus a finite scale works for every length iff there are finitely many bad primes. This only tests admissibility of the chosen catalogue, not whether its entries can all be consecutive primes.

**For d=2 or d≥4**, the bad-prime list is finite and effectively computable. At depth 6 the least common scale is **597190=2·5·11·61·89**; at depth 9 it is just **10**. **Depth 3 is different**: its bad primes are exactly 2 and the primes for which 3 is a primitive root. Thus even the existence of a single scale at depth 3 is equivalent to *finiteness* of the base-3 Artin set. Under the GRH hypothesis in [Hooley's theorem](https://www.degruyterbrill.com/document/doi/10.1515/crll.1967.225.209/html), no fixed scale works. The [October 2026 OpenAI preprint](https://github.com/openai/math/tree/main/preprints/Primitive-roots-for-every-admissible-integer-base-October-4-2026) also claims unconditional infinitude for each base; the catalogue equivalence and finite-scale cases do not depend on that preprint.

## Exact finite sieve

Write the tail from a_d as x↦d x−c, where c=C_d−1 in the catalogue recurrence, and F=c/(d−1). For primes p>2d+1, transform labels by y=(d−1)x−c; the tail becomes y↦dy. If y_d=0 mod p, the tail is one point and cannot fill the wheel. Otherwise it is one nonzero multiplicative coset. If d is not a primitive root its size is at most (p−1)/2, and the d prefix labels cannot fill the complement. If d is primitive the tail is every nonzero residue, and the wheel is bad iff a prefix label supplies zero. Therefore the only large-prime candidates are factors of the finitely many nonzero prefix numerators (d−1)a_i−c, i<d. Test small primes directly by iterating the affine map until its first repeated value, and large candidates by the usual exact order test.

Why are the prefix numerators nonzero? At d≥4 the exact fixed point satisfies **a_(d−2)<F<a_(d−1)**. The left inequality follows from Newton expansion of C_d: subtracting (d−1)a_(d−2) leaves a nonnegative combination of the forward differences at 0, with the first difference coefficient d−2 and first difference 1. In fact the coefficient of n_t is (d−1)t/(d−t)·binom(d−2,t) for t≤d−2. Thus C_d−(d−1)a_(d−2)≥d−2>1. The right inequality is C_d−1< (d−1)a_(d−1), equivalently n_d−1<g_d, from the positive Newton expansion g_d≥n_d. At d=2 the sequence 2^j−1 misses −1 at every odd prime and needs scale 2.

At d=3 the prefix is (0,1,3), the tail starts at 7 and the map is x↦3x−2. Here F=1 is literally a prefix label. At an odd p≠3 the translated tail is 6 times the cyclic multiplication orbit of 3. The prefix adds zero and at most two nonzero residues; for p≥7 a proper orbit omits at least three nonzero residues. At p=5, 3 is primitive; at p=3 the catalogue takes only residues 0 and 1. Parity supplies the remaining bad prime. For finite K, all Artin primes at most K−2 are already forced into the scale, since the tail has K−3 entries, and no prime exceeding K can be forced.

This gives a literal link between the catalogue's affine fixed point and the arithmetic of [odd modular multiplication tables](https://github.com/eliottcassidy2000/math/blob/7e6856823d2ac7039daddb153c04d73ede8a04f8/research/aliquot-mersenne-receipts-and-collatz-square-seams.md). It differs from the [same-gap finite wheel cost](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md): here all primes and all lengths are handled by one affine orbit classification.

```js

function bin(n,k){let s=1n;for(let i=1;i<=k;i++)s=s*BigInt(n-i+1)/BigInt(i);return s;}
function setup(d){
 const a=[0n,1n,3n];
 function C(r){let s=0n;for(let j=0;j<=r-2;j++)s+=((r-j)%2?-1n:1n)*bin(r,j)*a[j];return s;}
 for(let i=2;i<d;i++)a.push(BigInt(i)*a[i]-C(i)+1n);
 return [a,C(d)-1n];
}
function prime(n){if(n<2n)return false;for(let p=2n;p*p<=n;p++)if(n%p===0n)return false;return true;}
function factors(n){if(n<0)n=-n;const s=[];for(let p=2n;p*p<=n;p++){if(n%p===0n){s.push(p);while(n%p===0n)n/=p;}}if(n>1n)s.push(n);return s;}
const mod=(a,p)=>(a%p+p)%p;
function bad(d){
 const [a,c]=setup(d),t=BigInt(d),cand=new Set;for(let p=2n;p<=2n*t+1n;p++)if(prime(p))cand.add(p);
 for(let x of a.slice(0,-1)){let v=(t-1n)*x-c;if(!v)throw Error("fixed prefix");for(let p of factors(v))cand.add(p);}
 let out=[];for(let p of [...cand].sort((x,y)=>Number(x-y))){if(p>2n*t+1n){const pow=(x,n)=>{let u=1n;for(;n;n>>=1n,x=x*x%p)if(n&1n)u=u*x%p;return u;};if(mod((t-1n)*a.at(-1)-c,p)!==0n&&factors(p-1n).every(q=>pow(t,(p-1n)/q)!==1n))out.push(p);continue;}let start=mod(a.at(-1),p),x=start,S=new Set,B=new Set(a.slice(0,-1).map(y=>mod(y,p)));while(!S.has(x)){S.add(x);B.add(x);x=mod(t*x-c,p);}if(BigInt(B.size)===p)out.push(p);}
 return out.map(String);
}

const expected={2:"2",4:"2,3,5",5:"2,5",6:"2,5,11,61,89",7:"2,5,13,23,61,67",8:"2,5,7,149,419",9:"2,5"};
for(const [d,s] of Object.entries(expected))if(bad(+d).join()!==s)throw Error(d);
```
