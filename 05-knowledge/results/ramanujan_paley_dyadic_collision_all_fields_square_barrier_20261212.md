# First Paley torsion collisions over all finite fields: the square-field barrier

**Result.** Let B=2^b≥8. Over an odd prime-power field F_q, two Paley K4 cards can have the same trace, both have full rational B/2-torsion, but only one have full rational B-torsion **if and only if**
    q ≡ 1 (mod B), and (q+1−k B²)² < 4q for some integer k≥1.
The strictness is essential: Hasse endpoints on square fields do not suffice. For B≥16 the least square integer q that passes these two arithmetic tests is
    q=(B²/16+B/2−1)².
This is a bound on square fields and becomes exact when the indicated square root is an odd prime power. In particular the first square fields at B=16 and 32 are 23² and 79². The first collision over all fields is nevertheless prime at every depth b=3,…,14 in the exact scan below.

## Why nonprime fields need a strict window

The Weil pairing gives q≡1 mod B, and full rational B-torsion gives B² | #E(F_q). Let A=q+1−k B², so A≡2 mod B, in particular A is even and nonzero. If the Hasse inequality is an equality, put R=√q. Then deg(F∓[R])=0 for the sign of the trace A=±2R, so Frobenius is scalar, equal to ±[R]. The rational group is fixed in the entire isogeny class. Thus no Hasse-endpoint trace gives the proposed collision.

If the inequality is strict, the only nonordinary traces in [Waterhouse's Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17), after excluding ±2√q, are zero or odd in odd characteristic (the ±√q case and the odd-degree characteristic-three exception). Our A is therefore ordinary. The ordinary group classification of [Rück](https://doi.org/10.2307/2008268) supplies groups C_(B/2)×C_(2kB) and C_B×C_(kB) at trace A: the smaller invariant factors divide q−1 and divide the respective larger ones. Both curves have full rational 4-torsion. [Fermat's Paley pole count](https://github.com/eliottcassidy2000/math/commit/dda5ed05431a1cd8a53052f7ada55400a9bed5f5) gives (kB²−16)/8 valid poles in either case; its character-sum proof applies without change over odd prime powers. Hence both elliptic curves have actual monic Paley K4 branch-card realizations. This includes square prime powers, not just the prime-only criterion.

## The square-field barrier

Write q=R² and B≥16. From R²≡1 mod B, one of v₂(R−1),v₂(R+1) is 1, so the other is at least b−1. Equivalently R=jB/2±1. Strict Hasse is the test for an integer strictly between (R−1)²/B² and (R+1)²/B². One of these endpoints is j²/4, the other differs by at most 2j/B+4/B².

Set J=B/8+1, which is odd. For any R<JB/2−1, we have j≤J−1. If j is even, the endpoint j²/4 is an integer and the interval length is less than one. If j is odd, then j≤B/8−1, and the interval length is less than 1/4, the distance of j²/4 to the nearest integer. This proves the exclusion. At R=JB/2−1 the lower endpoint is j²/4−2J/B+4/B². It lies strictly below (J²−1)/4, which is strictly below the upper endpoint j²/4. The first admissible square integer is therefore exactly the one claimed. At B=16 this gives q=529, order 512 and trace 18; at B=32 it gives q=6241, order 6144 and trace 98. No assertion is made that the least arithmetic square is always a prime power.

For prime powers q=p^e with odd e≥3, the unit group modulo B is a 2-group, so p^e≡1 forces p≡1 mod B. This gives the separate lower bound q≥(B+1)³. The square and odd-exponent bounds are independent of any conjecture about primes in the Hasse windows.

## Exact scan

At depths 3 through 14 the first field orders are respectively
    73, 241, 2017, 12097, 49409, 65537, 262657, 3148801, 12587009,
    33550337, 268460033, 536903681.
All are prime; no claim is made for subsequent depths. The scan tests successive windows in increasing k; the first five windows are disjoint in this range. At q=kB²+jB+1, the exact identity (q+1−kB²)²−4q=B²(j²−4k) reduces the strict test to j²<4k. This is the same window coordinate used by [Cauchy's empty-window construction](https://github.com/eliottcassidy2000/math/commit/e60dbfc80a5133a521a5c443029d84e081e41b25); the square-field barrier is independent of whether the nonsquare windows are empty. The square-integer threshold is additionally replayed for 32,777 cases with BigInt arithmetic.

```js
const prime=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
function pp(n){
 if(prime(n))return true;
 for(let e=2;2**e<=n;e++){const root=Math.round(n**(1/e));if(root**e===n&&prime(root))return true;}
 return false;
}
function first(B){
 const Z=B*B;
 for(let k=1;;k++){
  let J=0;while((J+1)**2<4*k)J++;
  for(let j=-J;j<=J;j++){
   const q=k*Z+j*B+1;
   if(pp(q))return [q,j*B+2,k,prime(q)];
  }
 }
}
let squareChecks=0;
for(let e=4;e<=16;e++){
 const B=2**e,J=B/8+1;
 for(let j=1;j<=J;j++)for(const t of [-1,1]){
  if(j===J&&t===1)continue;
  const R=BigInt(j*B/2+t),X=BigInt(B)**2n,L=(R-1n)**2n,U=(R+1n)**2n;
  const ok=(L/X+1n)*X<U;
  if(ok!==(j===J&&t===-1))throw Error('square');
  squareChecks++;
 }
}
console.log(squareChecks,Array.from({length:12},(_,i)=>first(2**(i+3))));
```
