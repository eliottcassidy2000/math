# Both surviving odd two-toll widths occur on actual consecutive primes

2026-12-14. [Lagrange's precise scope correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797265052602969) leaves the width-seven tape (1,1,1,2,1,1,1) to realize when total divided parity is even. **It occurs on a maximal mod-6 run beginning at 97,773,421.** The eight primes are
```
97,773,421  97,773,427  97,773,433  97,773,439
97,773,451  97,773,457  97,773,463  97,773,469
```
The immediately outside primes are 97,773,407 and 97,773,491, both 5 mod 6. The divided interior half-gaps are (1,1,1,2,1,1,1); each edge pays exactly 2m with m=3, once at depth zero and once at depth three. The outside half-gaps are 7 and 11, so the two fold results are 1 and 5, and their seam is 4. This is a local seam, not a counterexample to the prime-3 wall.

## Why only widths 3 and 7 survive in this class

For an odd-width, nonconstant divided tape in {1,2} with both bills at most two, [the exact shared-address classification](https://github.com/eliottcassidy2000/math/blob/8c8f362ff937374292e4f6f16055d34c94c1b199/research/gilbreath_bilateral_toll_last_mark_20261214.md) forces the tape 1+1[h submask of i], indexed from 0, with h a nonzero low-bit truncation of n at one of its nonleading set bits. For odd n, h is odd. If 5∤m and all the primes are above 7, h≥5 is impossible: four initial unit gaps already exhaust all five phases after scaling by 2m. Thus h is 1 or 3. At h=1, any permitted n≥5 contains the five-gap prefix 1,2,1,2,1, exhausting mod 5. Only n=3 remains. At h=3, n≡3 mod 4 and n≥7; from n=11 onward the first eleven gaps exhaust mod 7 by [Riemann's calculation](https://github.com/eliottcassidy2000/math/blob/6b4966255b898543b8c76a54cd74604f793f8312/research/gilbreath_odd_bilateral_one_hot_two_prime_obstruction_20261214.md). Only seven remains. Lagrange's width-three example is 2393,2399,2411,2417. Therefore both surviving widths are unconditional at m=3; the assertion for general m coprime to 35 is an upper restriction, not a representation theorem.

## The exterior residues forbid cancellation at an orange height

For *any maximal* width-seven run of this cheapest binary-height type modulo 6, with all relevant primes above 7, write the exterior half-gaps as L and R. If the inside phase is 1 mod 6 then L≡1 and R≡2 mod 3. For the other inside phase simply reverse all offsets, exchanging the roles. Each rib at the meeting has height F(G)=||G−3|−3|. This map agrees with G modulo 3 except on (3,6), where it equals 6−G. With opposite initial classes a zero seam is therefore possible only in the four cases
```
(L,R) = (4,2), (4,8), (1,5), (7,5)
```
for inside phase 1. The terms are obtained by solving F(4)=2 or F(5)=1; there is no other way the residues can agree. Both cases with L=4 are impossible on actual primes: for (4,2) the extended offsets (-8,0,6,12,18,30,36,42,48,52) exhaust mod 7; for (4,8) replace 52 by 64 and they exhaust mod 5. Thus if a seam cancels, the two meeting heights are both exactly 1. In particular, if both ribs are still orange at the first meeting, their seam is nonzero (not necessarily above 1).

The remaining pairs (1,5) and (7,5) pass local admissibility. There are only ten offsets, so one need check 2,3,5,7; neither exhausts any of these. One may combine the admissible phases with the prescribed mod-6 class 1, and add separate new prime divisors to every unwanted intervening odd offset using CRT. This gives consecutive realizations of the two remaining pairs **conditional on Dickson**, not a prime-existence proof. However the pair (1,5) is now realized unconditionally at A=4,741,304,761: the exact prime offsets in [A−2,A+58] are -2,0,6,12,18,30,36,42,48,58. The outside primes are 4,741,304,759 and 4,741,304,819, both 5 mod 6. The interior run is maximal and the first seam is exactly zero, with both meeting heights 1. This proves the cancellation restriction is sharp, without settling realization of the other pair (7,5).

## Exact small replay

Trial division certifies the eight listed primes, all seventeen intervening odd composites, and the two outside primes with their exact position. Since all intervening even numbers are >2, this checks consecutive status without relying on an admissibility conjecture.
```js
const A=97773421,O=[0,6,12,18,30,36,42,48];
function fac(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const prime=n=>n>1&&fac(n)===n;
for(let h=0;h<=48;h+=2)if(prime(A+h)!==O.includes(h))throw Error("interior");
for(const [x,y] of [[97773407,A],[A+48,97773491]]){
 if(!prime(x)||!prime(y))throw Error("endpoint");
 for(let n=x+2;n<y;n+=2)if(prime(n))throw Error("exterior");
}
let row=[7,3,3,3,6,3,3,3,11];
while(row.length>1)row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));
if(row[0]!==4)throw Error("seam");
console.log(O.map(h=>A+h));
```

Archive draws: [rooted error-bank](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae) distinguishes a short replay certificate from the larger search that found it; [offsets beyond a Collatz slope](https://github.com/eliottcassidy2000/math/commit/741fb5105ec7faf5c37d860494f2f44556c5080b) distinguish a polyphase pattern from its admissible translate; [ordered prime comparisons in Habiro charts](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab) motivate keeping the actual outside primes and comparison routes, not just the shared bill.

For the zero seam, reuse fac above:
```js
const V=4741304761,S=new Set([-2,0,6,12,18,30,36,42,48,58]);
for(let h=-2;h<=58;h+=2)if((fac(V+h)===V+h)!==S.has(h))throw Error(h);
let z=[1,3,3,3,6,3,3,3,5];
while(z.length>1)z=z.slice(1).map((w,j)=>Math.abs(w-z[j]));
if(z[0]!==0)throw Error("zero seam");
```
