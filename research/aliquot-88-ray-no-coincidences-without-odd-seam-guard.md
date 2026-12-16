# The 88p aliquot shadow has no accidental meetings, even without the odd seam

In the [aliquot prime-ray construction](https://github.com/eliottcassidy2000/math/blob/8caf6610ce7544f6aaa9500807fb9fef3c6aa308/research/aliquot-collatz-shadow-prime-rays-and-phase-seams.md), the two starts are x=88p and y=92p+180. They form a genuine aliquot pair if p is prime and p∤88. The earlier nonmeeting statement excluded finitely many parameters at each horizon. In fact **there are no exceptions**: for any integer p>0, if p≡−45 mod 2^H, the two actual shortcut trajectories share no height at any pair of times 0≤i,j≤H. No odd CRT condition or primality is needed for the nonmeeting statement itself. This does not assert nonmeeting after the guarded prefix.

## Separate the actual height from its affine shadow

Let g_i=T^i(−3960), A_i=3^(number of odd inputs before i), and c_i=A_i/2^i. The dyadic guard makes both actual arms follow the same parity tape as g_i through the stated horizon. Exactly,
```
X_i = g_i + 88 c_i (p+45)
Y_i = g_i + 92 c_i (p+45).
```
The shadow reaches −7 at i=17, and then cycles through −10,−5. All its values lie between −3960 and −5. Three reductions remove the time-unbounded part of the comparison.

- If g_i=g_j, equality would force c_i/c_j=23/22, impossible by the prime factors 11 and 23.
- If both times are on the cycle and the shadows differ, their difference is one of ±2,±3,±5. Both affine corrections are divisible by four since p+45 is divisible by 2^max(i,j). The heights are unequal.
- If one time is before 17 and the other is at least 200, all preperiod c_i≤1 (finite check below). At 17, c_17=243/2^17. In the cycle each complete rotation multiplies c by 9/8, and the partial multipliers from phase −7 are 3/2 and 3/4, so at time ≥200 there are at least 61 complete rotations and c≥(3/4)(243/2^17)(9/8)^60>729/512. Here (9/8)^6>2. Thus 88c_late−92c_early>33, and 92c_late−88c_early is larger still. The correction gap is greater than 33·2^200, dwarfing the maximum shadow gap 3955.

The finite replay below exhausts the other pairs before time 200. It also shows the particularly short direct proof when just the 19 guard is present: distinct shadows modulo 76 have only one collision, between times 10 and 15, and the exact carry rejects both orientations. The 13 guard in the older note is useful for the *39-layer quotient phase*, not needed for disjointness.

## A separate check on what the reverse compiler remembers

For H≥4, both numbers have valuation exactly 3 at the start. Their odd cores are 11p and (23p+45)/2. As p ranges over the units mod 3^12 each core is a permutation of those units, and the two core residues mod 3 are complementary, 2p and p. Exactly one core therefore has the immediate legal smaller odd predecessor; each individually has the published 247889 accepted unit classes of the [20-step reverse compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md). The counts are 106405 only on each side and 141484 both, the same as the old 20p ray, from inclusion–exclusion. Both actual odd cores already drop forward in two steps when the relevant parity prefix is admitted (it is 10 beginning at −495); this comparison isolates reverse memory, not new coverage. Odd table seams, the four-table [Mersenne gear](https://github.com/eliottcassidy2000/math/blob/e7a292027aedbba20dd5bf69e48fbed0a0bdff04/research/collatz-aliquot-mersenne-receipts-and-dyadic-mod19-seam-layers.md), and exact height equality must be read separately.

## Replay
```js
let x=-3960, a=1n;
const g=[], A=[];
for(let i=0;i<200;i++) {
  g.push(x);A.push(a);
  if(x%2){x=(3*x+1)/2;a*=3n}else x/=2;
}
if(g[17]!==-7 || A[17]!==243n || A.slice(0,17).some((v,i)=>v>2n**BigInt(i)))throw Error("shadow");
let tested=0;
for(let i=0;i<200;i++)for(let j=0;j<200;j++){
  if(g[i]===g[j] || i>=17&&j>=17 || (g[i]-g[j])%4)continue;
  const J=Math.max(i,j);
  const D=88n*A[i]*2n**BigInt(J-i)-92n*A[j]*2n**BigInt(J-j);
  const E=BigInt(g[j]-g[i]);
  if(!D || E%D===0n && E/D>0n && E/D*2n**BigInt(J)>45n)throw Error("join");
  tested++;
}
console.log({tested});
```
