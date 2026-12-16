# A new complete-packet primorial exception at 316767 flat marks

The [two-ended phase exchange](https://github.com/eliottcassidy2000/math/blob/766ce78476c6f18b6bad37d5202dacc952e2acfa/research/gilbreath-two-ended-fixed-shift-phase-exchange.md) gives the correct large-prime boundary tests as functions of the shift residue. It exposes a counterexample to the earlier [claim that complete phase 4 needs a multiplier only at \(L=15,135\)](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md). At **\(L=316767\)**, the least shift is **twice** the odd primorial through \(L\). This concerns the complete packet with the moving right strip, not the one-ended theorem.

## Direct certificate

Write \(P=\prod_{3\le q\le L,\ q\ \mathrm{prime}}q\). The phase-4 word in half-offsets has head \((0,2,2,9,17,17)\), \(L\) copies of 35, and right strip \((51,65,75,87,87)\). Its endpoints are \(ja+C_j\); the original doubling does not change the residue count at odd primes. Every admissible \(a\) is a multiple of \(P\), by the flat block. For \(a=P\) and \(a=2P\) all primes \(\le L\) are safe: the alphabet of constants has nine elements and misses a residue at 3, 5 and 7, as verified directly below. Primes \(>L+11\) are automatic. Only these two odd primes remain:

| prime \(q\) | \(P\bmod q\) | occupied classes at \(a=P\) | occupied classes at \(a=2P\) |
|---:|---:|---:|---:|
| 316769 | 316743 | 316769 | 316767 |
| 316777 | 195974 | 316767 | 316767 |

Thus the first choice fails and the second passes, with **all 316778 marks** included. This independently checks the boundary rule without relying on the rational-hole reduction.

## The proof error and its replacement

Wilson's theorem applies to the product \(D_p\) of **all odd integers** below \(p\), not the product \(P_p\) of odd primes below \(p\). For \(p\equiv1\pmod4\) it indeed gives \(D_p^2=-1\) modulo \(p\); if \(C_p\) is the product of the odd composite integers below \(p\), the corresponding identity is \(P_p^2=-C_p^{-2}\). For example even at the known \(p=661\) exception, \(P_p=635\bmod p\), whose square is **15**, not \(-1\). At the new prime \(P_p=-26\), whose square is **676**, not \(-1\). The same invalid transfer occurs in the [complete phase-0 claimed finite exception list](https://github.com/eliottcassidy2000/math/blob/d7b163b466ef8300308807e6bdf6fbe63b657a6c/research/heraclitus_gilbreath_exact_flag_primorial_three_exceptions_20261216.md). This note does not exhibit an extra phase-0 exception: it repairs what follows from the boundary tests without claiming the phase-0 list is false.

**Exact tariff for every \(L>463\)** in either of the eligible phase classes. The two-ended boundary test leaves only \(p=L+2\) if prime. Otherwise the least shift is \(P\). If \(p\) is prime, the forbidden lists for the shift modulo \(p\) are
\[
R_0=\{-35/4,-26,-20\},\qquad R_4=\{-11,-26,-52/3,-13\}.
\]
Just test \(P\bmod p\). If it is outside the relevant list, the multiplier is 1. If it is inside the phase-0 list, the multiplier is 2, since no element doubles to another. In phase 4 the only doubling relation is \(-13\mapsto-26\); in that case \(-39\) is outside the list and the multiplier is 3, and in every other hit it is 2. Distinct rational comparisons here remain distinct modulo \(p>463\) because every nonzero comparison numerator has absolute value at most 463. This gives an exact uniform rule, **not** a finite list of hits of those residue conditions over primes.

The earlier [local-density tail calculation](https://github.com/eliottcassidy2000/math/blob/3a6ae8d7e4360ba5cad93cf40ee127fd8340c0ef/research/gilbreath-primorial-packet-singular-series-universal-tail.md) uses only the coarse primorial bounds and is unaffected. Three atlas lenses: [named local versus global lifts](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global), [divisor symmetry versus the unit quotient](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient), and [the CRT bucket rule](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md). The certificate is only for endpoint admissibility, not actual prime occurrence or consecutivity.

## Exact replay

```js
const L=316767,A=new Uint8Array(L+12),P=[];
for(let q=2;q<A.length;q++)if(!A[q]){
 if(q>2)P.push(q);
 if(q*q<A.length)for(let j=q*q;j<A.length;j+=q)A[j]=1;
}
const E=[0,2,2,9,17,17,...Array(L).fill(35),51,65,75,87,87];
const C=[...new Set(E)];
if(C.length!==9||[3,5,7].some(q=>new Set(C.map(x=>x%q)).size===q))throw Error("small-prime alphabet");
const out=[];
for(const q of P.filter(q=>q>L)){
 let s=1;for(const r of P){if(r>L)break;s=s*r%q;}
 function occupied(t){
  const d=new Uint8Array(q);let n=0;
  for(let j=0;j<E.length;j++){const r=(j*s*t+E[j])%q;if(!d[r]){d[r]=1;n++;}}
  return n;
 }
 out.push([q,s,occupied(1),occupied(2)]);
}
if(JSON.stringify(out)!=="[[316769,316743,316769,316767],[316777,195974,316767,316767]]")throw Error("coverage");
const R0=[[-35,4],[-26,1],[-20,1]], R4=[[-11,1],[-26,1],[-52,3],[-13,1]];
const diff=([x,y],[u,v],t)=>t*x*v-u*y;
for(const R of [R0,R4])for(const u of R)for(const v of R)for(const t of [2,3])
 if(Math.abs(diff(u,v,t))>463)throw Error("unverified modular transfer");
const doubles=R=>R.flatMap(u=>R.filter(v=>diff(u,v,2)===0).map(v=>[u,v]));
if(doubles(R0).length||JSON.stringify(doubles(R4))!=="[[[-13,1],[-26,1]]]"||
 R4.some(v=>!diff([-13,1],v,3)))throw Error("tariff");
```
