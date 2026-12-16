# The endpoint wheel can erase the first safe bands entirely

For the odd-width doubling collar with base half-offsets
```
0, 1, 3, …, 2^(w−1)−1, 2^w−2,
```
the first unsafe half-gap x=1 is always wheel-admissible for odd w≥5. By contrast, the first geometrically safe band can be **entirely blocked**. The smallest such odd width is **21**: the band [19,23] is killed respectively by 5,3,11,13,3, and the first admissible safe input is **25**. The first width with the first *two* entire bands blocked is **403**, and its first admissible safe input is **415**. This is endpoint admissibility, not a statement about actual consecutive primes.

## Why only primitive-root primes can block a proposed endpoint

Shift every half-offset by one. The residues become the powers 2^0,…,2^(w−1), then 2^w−1, and finally 2^w−1+x. For an odd prime p where 2 is not primitive, the power subgroup has at most (p−1)/2 elements; adding two points cannot cover F_p (the nonprimitive case has p≥5). For primitive 2 and w<p−2 there are too few points. At w=p−2 the power list misses both zero and 1/2, but the penultimate residue is −1/2, already represented. Thus the only blocking p are those with 2 primitive and p−1≤w. As w is odd, the penultimate residue is nonzero; all nonzero residues are already covered by the powers. Such p excludes exactly x≡1−2^w mod p, as in the [independent mixed-wheel report](https://github.com/eliottcassidy2000/abstract-structures/blob/9b90c973bd47eff532be248da59521373dc4267e/concepts/residue-tree-precision/doubling-collar-height-wheel-equidistribution.md).

For x=1 the appended residue is 2^w, never zero. The prime 2 also cannot block because physical differences are even. The [doubling-collar band formula](https://github.com/eliottcassidy2000/math/blob/df9b61f0ff8fa1e24527cbb4613707a7fb35c276/research/gilbreath-doubling-collar-binary-ruler-and-height-law.md) has first band [w−2,w+2] and band centers w+8i−2popcount(i). Thus the arithmetic filter can force a jump to a later band, rather than merely trimming entries off the first one.

There are unconditionally infinitely many odd widths whose first band is blocked. Choose the five primes 11,13,19,29,37, where 2 is primitive. Require w≡1 mod 1260, the lcm of their p−1 values. Assign one prime to each a∈{−2,…,2} and require w≡−1−a modulo its assigned prime. All assigned primes are coprime to 1260. These congruences force w+a to be excluded and give w≡1197199081 mod 3673329660. More generally any supply of sufficiently many primitive-root primes for 2 in one dyadic interval lets this construction block an arbitrarily specified finite initial number of bands as the supply grows. No assigned odd prime in [P,2P] divides another assigned prime minus one. This latter unbounded-band extrapolation is conditional on that supply, for example the usual Artin density prediction, not on a claim that it has been proved.

## Finite replay

```js
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
function pow(a,n,p){let v=1;for(;n;n>>=1,a=a*a%p)if(n&1)v=v*a%p;return v;}
function primitive(p){let x=1;for(let j=1;j<p;j++){x=2*x%p;if(x===1)return j===p-1;}return false;}
const primes=Array.from({length:402},(_,i)=>i+3).filter(p=>prime(p)&&primitive(p));
let first=[];
for(let w=5;w<=403;w+=2){
 const P=primes.filter(p=>p<=w+1);
 const block=x=>P.find(p=>(pow(2,w,p)-1+x)%p===0);
 if(block(1))throw Error("unsafe endpoint");
 const pop=i=>{let n=0;for(;i;i&=i-1)n++;return n;};
 for(let i=0;i<3;i++){
  const center=w+8*i-2*pop(i), x=Array.from({length:5},(_,j)=>center-2+j).find(x=>!block(x));
  if(x!==undefined){if(i&&!first[i])first[i]=[w,x];break;}
 }
 if(w===21&&String([19,20,21,22,23].map(block))!=="5,3,11,13,3")throw Error("first band");
}
if(String(first[1])!=="21,25"||String(first[2])!=="403,415")throw Error("onset");
```
