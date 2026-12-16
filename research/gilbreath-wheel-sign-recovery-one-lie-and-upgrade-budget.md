# One false wheel report and the price of restoring signs

Start from the [exact noiseless four-phase sign threshold](https://github.com/eliottcassidy2000/math/blob/1f3391ac0380401716714f8234e2a53b0c40dece/research/gilbreath-four-phase-crt-sign-erasure-sharp-height.md). At each named odd prime p, the report is either d mod p (signed) or {d,−d} (sign erased). Restrict to positive amplitudes up to H that are units at every reported prime, and optionally at a disjoint odd guard modulus such as 15. One error means one prime's entire report may be substituted by an arbitrary value. This is adversarial correction, not a statistical sampling rate.

## Exact decoding criterion and factor search

With f false reports, unique recovery is possible iff any two admissible amplitudes differ on at least 2f+1 named reports. Hamming balls of radius f are then disjoint; for a pair at distance ≤2f one can split its disagreements between two transcripts to make a common received word. If there are m>2f primes, the first failure height is obtained by retaining every possible subset J of m−2f primes and finding the first two amplitudes that agree on J. This is also the exact erasure threshold when up to 2f report locations are known but their values are lost.

For each J, split its prime product into A and B, putting every signed prime of J into A. A matching pair has y−x=Au and y+x=Bv. Require u,v positive of the same parity, Bv>Au, (v,A)=(u,B)=1, and Au≠±Bv at the omitted and guard primes. Conversely these conditions are sufficient. For fixed residue classes of u,v modulo twice the product of the omitted and guard primes, choose the least positive u coprime to B in its class, then the least positive v coprime to A with Bv>Au in its class. This computes the exact first height (Au+Bv)/2 without treating a prime that was omitted from comparison as omitted from the unit condition. If 2f≥m, any two admissible amplitudes already yield ambiguity.

## Which primes should restore their signs?

For each x<y≤H, let d₀(x,y) be their Hamming distance with all signs erased. Let B(x,y) be the primes at which y≡−x and y≠x. Upgrading those primes to signed mode increases the distance by exactly |B(x,y)∩S|, where S is the chosen upgrade set. Consequently the least number of upgrades is the exact **multicover** of the named sets B(x,y), with demand max(0,2f+1−d₀(x,y)). It need not select the largest primes, and separately optimizing an all-correct transcript says nothing about the number of lies tolerated.

Example: five reports at 7,11,13,17,19, all amplitudes coprime to 15 and to the reports. The table maximizes the first ambiguity height with **one false report**, over the given number of signed upgrades. Recovery is guaranteed strictly below that height.
```
upgrades     optimal signed subset(s)          first ambiguity height
0            ∅                                62
1            {13}                             86
2            {7,11}                           122
3            {7,11,17}, {7,13,17}              124
4            {11,13,17,19}                     166
5            {7,11,13,17,19}                   1009
```
For zero upgrades the ambiguity is (29,62), differing only at 17 and 19. With all upgrades (8,1009) differ only at 17 and 19 because their difference is 7·11·13. Each table entry is an optimum over the abstract signed-subset design: it does not assert a single band length realizes each requested signed subset in the four-phase reader.

```javascript
const P=[7,11,13,17,19], G=P.reduce((a,b)=>a*b,15), gcd=(a,b)=>b?gcd(b,a%b):a;
const U=Array.from({length:1009},(_,i)=>i+1).filter(i=>gcd(i,G)===1);
const best=Array(6).fill(0);
for(let S=0;S<32;S++){
 let h=null;
 for(let j=1;j<U.length&&h===null;j++)for(let i=0;i<j;i++){
  const x=U[i],y=U[j];let d=0;
  for(let k=0;k<P.length;k++){
   const p=P[k];if((y-x)%p!==0&&((S>>k&1)||(y+x)%p!==0))d++;
  }
  if(d<=2){h=y;break;}
 }
 if(h===null)throw Error("unreached bound");
 const n=S.toString(2).replace(/0/g,"").length;
 best[n]=Math.max(best[n],h);
}
if(best.join()!=="62,86,122,124,166,1009")throw Error(best);
```

Related but distinct: the [Sudoku seven fixed reports](https://github.com/eliottcassidy2000/math/blob/dec4437954443cc477d8a368bc7ea253ffda8949/research/sudoku-seven-fixed-mod27-reports-one-lie.md) also use distance three, but decide a predicate rather than recovering the amplitude; the [Fano cubic checksum](https://github.com/eliottcassidy2000/math/blob/58484eff98cfee77073c1585636a0a31a9d987ff/research/rh-witt-fano-cubic-checksum-minimum-integer-span.md) optimizes one exact observer, not an adversarial bank. This wheel result does not estimate actual prime frequency.
