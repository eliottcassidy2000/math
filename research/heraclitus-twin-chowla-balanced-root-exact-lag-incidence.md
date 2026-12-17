# Exact incidence of short lags in the two-shore Chowla bank

The [root-conditioned Chowla reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) and [balanced named-root restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) isolate a conditional arithmetic estimate on two marked divisor shores. Here is a purely exact rule for **cross-root** lags in a pooled or dispersed bank. It works for odd prime powers and arbitrary odd moduli; no Chowla conjecture is assumed for the rule.

Write u=(n+1)/2 for odd n, so the roots are 4u²=1 mod q. Define the two shores of u to be g_+(u)=gcd(q,2u−1), g_−(u)=gcd(q,2u+1). A cap R admits a root if both shores are at most R. For two positions at u,u+h both to be roots it is necessary and sufficient that q divide h(h−1)(h+1). When this holds, set
```
A = gcd(q,h),  B = gcd(q,h−1),  C = gcd(q,h+1).
```
They are pairwise coprime with product q. All prime powers of q must lie wholly in one of them, since q is odd. On the B part the shift turns a minus sign into a plus, on C a plus into a minus, and on A the sign does not change. Thus every ordered root pair has exactly one mark S, a unitary divisor of A, and its four shores are
```
          g_+      g_−
start     SC       (A/S)B
end       SB       (A/S)C.
```
In particular, the exact number of pairs passing both caps is the number of unitary divisors S of A with
```
max(S,A/S) ≤ R/max(B,C).
```
If a lower bound L is also required on every shore, add min(S,A/S)≥L/min(B,C). Different endpoint caps can just be inserted in the four displayed inequalities. This keeps the full named factor split even at squareful q; the signed Liouville values on the starts are not folded away.

## A strict low-lag exclusion and its limit

Assume √q≤R<q. The lag h=1 is impossible for two eligible roots: it requires one shore to be q. If 1<h and h+1<q/R, any eligible pair requires B,C>1 and at least two distinct primes in A. Indeed if one of B,C equals one, q≤h(h+1)<q, impossible. If A admits only the two trivial splits, the cap imposes A·max(B,C)≤R and hence q≤R·min(B,C)≤R(h+1), also impossible. Thus these very short *cross-root* lags are absent altogether on moduli with at most three distinct prime factors. Same-root energy uses h divisible by q in u-coordinates, so it does not create an exception in this range.

Four primes really can give the shorter lag. For q=3·5·29·31=13485 and R=155, the eligible roots are 1783,1813,11672,11702. The smallest circular gap is 30, even though q/R=87. At h=30 the mark is A=15, B=29, C=31, and the two successful splits are (3,5) and (5,3). The short gap is created only after the shared component is split across both shores.

The following replay separately enumerates roots, caps and all lags for every odd q through 301. It checks 350,872 triples (q,R,h); the larger example is independently listed above. There is no use of random parity. The rule removes or compresses terms in a four-point expansion on the same modulus; it is not an estimate of the signed four-point sum across moduli, and does not prove the Hardy–Littlewood triangle bound.
```js
const g=(a,b)=>b?g(b,a%b):a;
let checked=0,close=0;
for(let q=3;q<=301;q+=2){
 const U=[];for(let u=0;u<q;u++)if((4*u*u-1)%q===0)U.push(u);
 for(let R=Math.ceil(Math.sqrt(q));R<=Math.min(2*Math.ceil(Math.sqrt(q)),q-1);R++){
  const subset=new Set(U.filter(u=>Math.max(g(q,Math.abs(2*u-1)),g(q,2*u+1))<=R));
  for(let h=0;h<q;h++){
   let count=0;const d0=g(q,h),p=g(q,Math.abs(h-1)),m=g(q,h+1);
   if(h*(h-1)*(h+1)%q===0)for(let S=1;S<=d0;S++)if(d0%S===0&&g(S,d0/S)===1&&Math.max(S,d0/S)*Math.max(p,m)<=R)count++;
   const ref=[...subset].filter(u=>subset.has((u+h)%q)).length;
   if(count!==ref)throw Error([q,R,h,count,ref]);
   if(h>0&&h+1<q/R&&count){if(p===1||m===1||!Array.from({length:d0-2},(_,i)=>i+2).some(i=>d0%i===0&&g(i,d0/i)===1))throw Error("short structure");close++;}
   checked++;
  }
 }
}
console.log({checked,close});
```
