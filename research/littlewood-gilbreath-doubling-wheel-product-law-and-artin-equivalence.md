# The doubling-collar endpoint wheel is an exact product law across widths

Fix any finite set P of odd primes for which 2 is primitive. Consider **odd widths w past all activation cutoffs** w≥p−1. For each p in P, the wheel blocks half-gaps x≡1−2^w (mod p). For affine marked sites x=w+a, this says that p kills precisely the offset residue
```
 B_p(w)=1−w−2^w mod p.
```
The vector of B_p over a full odd-width period is **jointly uniform on the product of all residue classes**. In particular the blockers are independent over widths. This concerns the endpoint wheel, not prime gap probabilities.

## Why the dependencies among p−1 do not matter

Take the even period T=lcm over p∈P of p(p−1). A uniform odd residue w mod T has independent prime-power coordinates, with the 2-coordinate restricted to odd residues. Reveal them in increasing prime order, including primes of T not in P. At prime p, w mod (p−1) is already fixed, because all its prime factors are smaller. Therefore 2^w mod p is fixed. The fresh coordinate w mod p is uniform independently of all reveals so far, and subtracting it makes B_p uniform independently of the earlier blocker choices. This is an exact CRT argument and does not require putting the primes in one dyadic interval.

For any finite set A of offsets, the fraction of odd widths for which every one remains admissible to this wheel is
```
 product_(p in P) [1−|A mod p|/p].
```
For the fraction on which **every** site in A is blocked, apply inclusion-exclusion over sites that survive. This works even for offsets that coincide modulo some primes. The fixed finite-wheel law does not by itself identify the distribution at a cutoff growing with w.

## The first five-site safety band

Take A={−2,−1,0,1,2}. Prime 3 blocks two sites with probability 2/3 and one with probability 1/3. For p≥5 the five sites are in distinct residues. Writing
```
 E(k) = sum_(j=0)^k (−1)^j binom(k,j) product_(p in P, p>3) (1−j/p),
```
the complete-erasure fraction is (2 E(3)+E(4))/3 whenever 3 is included. For the primitive-root wheel through 13 this is **4/715**, through 37 it is **73064/2915341**, and through 100 it is about **4.5312%**. These are proportions over a whole period of sufficiently large odd widths. They are compatible with [individual onset widths 21 and 403](https://github.com/eliottcassidy2000/math/blob/fac353714400d3a9711f2720e7796327f7fc7fdb/research/gilbreath-doubling-collar-first-safe-bands-erased-by-endpoint-wheel.md), but do not count among small widths where the primes are still turning on.

## Unbounded initial erasure is equivalent to the primitive-root infinitude assertion

If infinitely many primes have primitive root 2, then any fixed finite initial collection of safety bands can be entirely erased on a positive-density set of odd widths. Choose one distinct active prime per site, assign its blocker to that site's offset, and use joint uniformity. All sufficiently large widths in those progressions have those bands. Extra primes can only block further sites. In particular this uses **infinitude**, not Artin's predicted density. The [October 4 preprint](https://github.com/openai/math/blob/main/preprints/Primitive-roots-for-every-admissible-integer-base-October-4-2026/primitive-roots-all-integer-bases.pdf) states the needed infinitude in its main result for base 2; the collar implication uses precisely that assertion.

Conversely, suppose only finitely many such primes exist, and let M be their product. The [band centers](https://github.com/eliottcassidy2000/math/blob/df9b61f0ff8fa1e24527cbb4613707a7fb35c276/research/gilbreath-doubling-collar-binary-ruler-and-height-law.md) have offsets 8i−2 popcount(i). Take i to be the sum of ell distinct powers of two with exponents multiples of ord_M(2). Then i≡ell mod M, popcount(i)=ell, and the center offset is 6ell mod M. Let ell range from zero to M/gcd(6,M)−1. Adding a shift in {−2,…,2} covers all classes modulo M. This is a **finite** collection of band indices, independent of w. Given any width, choose a survivor class by CRT outside each single blocker, then take its representative from those bands. For large widths all those bands exist. Hence there is a uniform bound on the number of initial bands that can be erased if the primitive-root prime set is finite.

If the reciprocal sum over primitive-root primes diverges, then for each fixed initial collection of bands the full growing wheel erases it on a density-one set of odd widths. Indeed, the survival probability of any one marked offset on a finite subwheel is product(1−1/p); a union bound tends to zero as that fixed subwheel grows. The reciprocal divergence is stronger than what the infinitude argument needs, and does not follow merely from a lower count of order x/(log x)².

## Small replay

```js
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2;}
function primitive(p){let x=1;for(let i=1;i<p;i++){x=2*x%p;if(x===1)return i===p-1;}return false;}
function gcd(a,b){return b===0n?a:gcd(b,a%b);}
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}
function density(Y){
 const P=Array.from({length:Y-4},(_,i)=>i+5).filter(p=>prime(p)&&primitive(p)).map(BigInt);
 const D=P.reduce((s,p)=>s*p,1n);
 const q=m=>Array.from({length:m+1},(_,j)=>choose(m,j)*P.reduce((s,p)=>s*(p-BigInt(j)),1n)*(j%2?-1n:1n)).reduce((s,x)=>s+x,0n);
 const N=2n*q(3)+q(4), G=gcd(N,3n*D);return {N:String(N/G),D:String(3n*D/G),p:P.length+1,approx:Number(N*1000000n/(3n*D))/1000000};
}
const c=density(13);
if(c.N!=="4"||c.D!=="715")throw Error("density");
const counts=Array.from({length:5},()=>0);let n=0;
const P=[3,5,11,13],T=8580;
const power=(a,n,p)=>{let v=1;for(;n;n>>=1,a=a*a%p)if(n&1)v=v*a%p;return v;};
for(let w=1;w<T;w+=2){
 const r=(w,p)=>((1-w-power(2,w,p))%p+p)%p;
 const a=P.map(p=>r(w,p));
 if([-2,-1,0,1,2].every(x=>P.some((p,j)=>(x-a[j])%p===0)))n++;
}
if(n!==24)throw Error("full-period replay");
console.log([13,37,100].map(Y=>[Y,density(Y)]));
```

The product law is analogous to the [histogram wheel refinement](https://github.com/eliottcassidy2000/math/blob/6b96c51f892c99548ede99aaabc95f25c0d630f7/research/littlewood-gilbreath-collar-linear-height-histogram.md), but it randomizes the width over a full period rather than the input inside a fixed collar. No consecutive-prime realization follows.
