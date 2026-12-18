# A Prouhet digit fiber can pass a whole twin wheel exactly and still hide a divisibility veto

This is an exact finite local result, not a Hardy–Littlewood estimate. It combines [Winter's positive Armstrong census](https://deimel.org/rec_math/dik2.htm), the [radix-circle atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e1a3d1767ca2eb799149e38a2a4fb19175d5c3f4/abstract-concepts/narcissistic-digit-circles-and-trimmed-twin-window.md), and the [24-mark cubic Prouhet library](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md).

## All fifteen counts: a new split of the old permutation census

For each tally, permute its digits in its own radix, disallow leading zero, and first test only primes dividing b(b−1). The last digit determines the test at factors of b; the total digit sum determines it at factors of b−1. “Common veto” means each permutation has one of its two entries divisible by that prime (not necessarily the same entry). Such a local screen excludes equality with the prime too; the last column is the exact prime-pair test. There is no exception to the screen among the actual twins here.

| b | positive count | factorization | spelling | common veto primes dividing b(b−1) | local survivors | actual twin starts |
|---:|---:|:---|:---|:---|:---|:---|
| 2 | 1 | unit | 1 | — | 1 | — |
| 3 | 5 | 5 | 12 | — | 5 | 5 |
| 4 | 11 | 11 | 23 | — | 11 | 11 |
| 5 | 17 | 17 | 32 | — | 17 | 17 |
| 6 | 30 | 2·3·5 | 50 | 2, 3, 5 | — | — |
| 7 | 59 | 59 | 113 | — | 59, 71, 155 | 59, 71 |
| 8 | 62 | 2·31 | 76 | — | 55 | — |
| 9 | 58 | 2·29 | 64 | 2, 3 | — | — |
| 10 | 88 | 2·2·2·11 | 88 | 2, 3, 5 | — | — |
| 11 | 134 | 2·67 | 112 | 2 | — | — |
| 12 | 87 | 3·29 | 73 | 3 | — | — |
| 13 | 201 | 3·67 | 126 | 3 | — | — |
| 14 | 103 | 103 | 75 | 7 | — | — |
| 15 | 202 | 2·101 | D7 | 2, 3 | — | — |
| 16 | 293 | 293 | 125 | 5 | — | — |

There are eight local survivors in 37 permutations; five are actual twin starts. The three survivors that fail are 1, 55, 155; the latter two are screened by primes outside b(b−1). Base 14's entire orbit dies at 7 through the last digit, independently of the digit-sum test. Base 16 dies at 5 through the digit sum, although its original 293 is prime. Base 15 gives two differently sourced obstructions: 202=2·101 is the positive count and its orbit dies already at 2; 203=7·29 includes zero, changes the digits to D8, and both permutations (203,133) are 0 mod 7. The numerical coincidences here are not estimates for large primes.

## Exact finite-wheel theorem

Take b≥2 and q coprime to b; put g=gcd(q,(b−1)^4). There is a family of (q/g)^2 distinct base-b integers in one digit histogram, with the same positional power sums of degrees 0,1,2,3 for each digit separately, exactly uniform on a coset modulo g inside Z/q. Moreover one can prescribe a fixed suffix of at least two digits and then (n+2) has the same invariants across the family as long as the suffix addition does not overflow. A fixed leading digit prevents leading zero. Here “exactly uniform” refers to the explicitly generated family, not to every word in its moment fiber.

Use P(z)=∏_(s∈{1,3,4,7})(1−z^s) and Q(z)=∏_(s∈{1,5,11,13})(1−z^s). Both have coefficients in {0,±1}, with respectively four and eight sites of each sign. In a fresh window, flip the 1s from its minus sites to its plus sites, leaving zeros elsewhere. The jump is b^tP(b) or b^tQ(b) for a window starting at t. Multiplicity four at z=1 preserves moments of the 1s by the falling-factorial basis, hence those of the 0s by subtraction. All other digits are unchanged. With K=(b−1)^4, P(b)/K and Q(b)/K are coprime: their factors [s]_b have pairwise coprime lengths across the two lists after ignoring 1, and gcd([a]_b,[c]_b)=[gcd(a,c)]_b. This identity follows by Euclidean division on the lengths, since [a]_b is coprime to b.

Make r=q/g disjoint copies of each template, all starting at shifts divisible by ord_q(b) (for q=1 use any shifts). Independently choose i,j uniformly from 0,...,r−1 and flip the first i copies of P and first j copies of Q. All r² outputs are distinct by disjoint support. Modulo q the output is n₀+iP(b)+jQ(b). Its varying part is a group homomorphism from (Z/r)^2 onto gZ/q, because gcd(q,P(b),Q(b))=g; every fiber has r elements. Any modulus supported on primes dividing b can separately be fixed by putting these windows high enough. The displayed proof works for any two-template universal library with the corresponding moment order.

## What 59 buys: arbitrary finite screens without any carry ambiguity

Use base 7 and the fixed suffix 113 (decimal 59), which becomes 115 when adding two. Use a fixed leading 6, and place all switches above the suffix. There are 12r marks of digit 1 in every board, so n≡59 mod 6; the suffix also fixes n≡3 mod 7. Both entries pass 2,3,7. For any squarefree q coprime to 42, the theorem has g=1. The family is exactly uniform mod q, so the fraction passing the whole wheel is ∏_(p|q)(1−2/p). For any further prime ℓ∤42q, build with qℓ and restrict to n≡0 mod ℓ. This subfamily still has exact uniformity mod q, and still has the same two digit histograms and all the same moments, yet contains **no** twin primes: all starts are larger than ℓ if the leading mark is placed high enough. One can equally take n≡a mod ℓ with a avoiding 0 and −2 and get the same named q distribution, without claiming actual twin primes in that subfamily.

Replay at q=55: ord_55(7)=20. Take stride 40, start the first P copy at 20 and first Q copy at 2220, and put the leading digit at 4420. The common anchor is 10 mod 55 and the jumps are 5 and 27. Each residue occurs 55 times among 3025 words; 1485 pass both 5 and 11. Of those passing 5, exactly 165 are 0 mod 11, all composite. For fixed q=5, adding the 11 mark therefore shows exactly what is missed by the preserved moments and the wheel through 5 (and even by the additional 7 test).

A simple independently replayable residue check:
```js
const C=Array(55).fill(0);
for(let i=0;i<55;i++)for(let j=0;j<55;j++)C[(10+5*i+27*j)%55]++;
const good=(a,p)=>a%p!==0&&(a+2)%p!==0;
if(C.some(x=>x!==55))throw Error("uniformity");
if(C.reduce((s,v,a)=>s+(good(a,5)&&good(a,11)?v:0),0)!==1485)throw Error("wheel");
if(C.reduce((s,v,a)=>s+(good(a,5)&&a%11===0?v:0),0)!==165)throw Error("composites");
```

## The proof boundary

The bridge is the difference between an invariant and an actual-prime weighting. The census lets a fixed digit histogram pin a candidate power sum; the Prouhet product lets us vary a number without moving that histogram or its cubic position marks. Exact finite-wheel uniformity even with these marks does not control which slices the actual twin-prime measure occupies. In the [large-divisor switch](https://github.com/eliottcassidy2000/math/blob/6eb6ce276660c464c4a93bafd432b3c995c1a1cf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md), the small-divisor main term is already available; cancellation in the signed long-divisor Möbius/von Mangoldt sum remains necessary. This finite construction neither supplies nor contradicts that cancellation.
