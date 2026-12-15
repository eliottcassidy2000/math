# Sharp gap cap for modular ambiguity under a pinned Gilbreath wall

The [all-modulus strip theorem](https://github.com/eliottcassidy2000/math/blob/c69529d7fe7a62d5381bc6e1a24a994634d3402c/research/gilbreath_any_modulus_pinned_strip_sharp_positive_gap_alias.md) determines the first ambiguous column when there is no gap cap. Here the cap is fixed and the question is whether *any* ambiguity anywhere can occur. The arithmetic application is to eliminating model candidates in a finite prime hull, not proving that the wall is pinned.

## Exact cap

Use equally long finite integer tapes beginning 2,3, with later labels odd and strictly increasing. Require the full leading wall in both gap triangles to be identically 1. Require the entire input and difference arrays to agree modulo M, but the tapes to differ. The smallest allowed maximum gap is
```
4                         if M divides 2;
lcm(4,M)+2                otherwise.
```

**Lower bound.** For M dividing 2, cap 2 gives just one possible tape of each length. Otherwise both walls are pinned. Compare the first different column. In column one the only values are 0 and 2, which cannot agree modulo M. Farther right, the parents in the preceding column of an inverse diamond are the same in both charts, so the two distinct answers differ by twice an even parent. Their difference is a nonzero multiple of L=lcm(4,M). If the cap is ≤L, the only possible pair of nonnegative even heights separated by L is 0,L. In the top gap row zero is not allowed, and in every deeper row to the right of the wall the heights are ≤L−2: a difference of two positive even top gaps bounded by L is at most L−2, and the maximum of a nonnegative interior never increases under another absolute difference. This rules out the pair. Since all gaps after the first are even, cap L+2 is the first remaining possibility.

**Attainment.** The caps 4 for M|2 are realized by gap tapes (1,2,2) and (1,2,4). For the other case write B=L/2, which is even. Build the common gap prefix from 1, then a ramp 2,4,…,B; arrange at least B/2+1 consecutive copies of B at the end of the ramp, then append B+2. Finish the two tapes with 2 and 2B+2, respectively. All earlier walls equal 1: after the first even gap 2, every difference between consecutive even gaps in the common prefix is 0 or 2, and subsequent differences preserve that alphabet, which fixes the wall value 1.

The two terminal gaps differ by 2B, a multiple of M, and the first affected deeper value is B on **both** sides. That value folds against the successive right-edge drivers from the common prefix. In its gap-difference row the last entry is 2 (from B to B+2) preceded by at least B/2 zeros. Therefore the first B/2 such right-edge drivers are all 2: one terminal 2 over zeros survives on the rightmost edge for that many folds. They reduce B by steps of 2 down to zero. All remaining even interior drivers are 0 or 2, so the terminal value stays in that alphabet up to the final comparison with the preceding wall 1. Both apices are 1. The two arrays coalesce after the very first affected fold, and their maximum gap is 2B+2. This is a construction with positive gaps; it does not keep the decisive comparison sign, or assert the labels are prime.

## Finite prime-screen consequence

The [six parity candidates at width k=13](https://github.com/eliottcassidy2000/math/blob/c48b97f1d8e0490c9e4b2621dc4bb32beb2c0d6f/research/gilbreath_wide_band_restored_color_width_spectrum_and_prime_screen_20261215.md) use M=2^13−25=8167. Through the first 262160 primes (terminal prime 3,681,413), the largest actual gap is 148, between 2,010,733 and 2,010,881. In particular the required parent B=16334 cannot physically occur in any of those prime-gap triangles: absolute differences never exceed the global top gap maximum. More generally no two *pinned-wall, positive* tapes with gaps at most 148 can share the full mod-37 chart and differ, since lcm(4,37)+2=150. By the sharpness construction, 37 is the smallest fixed modulus with this universal guarantee at cap 148. That is a bounded-model readout, not a method for deducing the chart from primes or the truth of the leading-wall conjecture.

The plateau device reuses the [binary gap-change wheel walk](https://github.com/eliottcassidy2000/math/blob/ea673986aa16dcdb55ff5e93707632e8b3edf0b0/research/gilbreath_full_sign_alias_through_seven_sharp_walk_cap.md) and the [short terminal residue recursion](https://github.com/eliottcassidy2000/math/blob/4d3395b63d70791c9ffc10fd0e2638c7bab3b788/research/ramanujan_gilbreath_signfree_terminal_single_progression_20261215.md). The [M+4 threshold for delayed full-sign aliases](https://github.com/eliottcassidy2000/math/blob/74ec6f42e3efb55bc0e7540c331cac2f6977daf5/research/gilbreath_sharp_gap_cap_delayed_full_sign_residue_alias.md) asks for the opposite kind of extra data (same signs, potentially different wall), so that cap is not interchangeable with the one proved here. [Odlyzko's original computation](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf) remains a separate verification of the prime conjecture in a large finite range.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function tri(g){let a=[];while(g.length){a.push(g);g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}return a;}
for(let M=1;M<=400;M++){
 let P,Q,C;
 if(2%M===0){P=[1,2,2];Q=[1,2,4];C=4;}
 else{
  const B=2*(M/gcd(M,4));
  let A=[1];for(let x=2;x<B;x+=2)A.push(x);
  for(let i=0;i<B/2+1;i++)A.push(B);A.push(B+2);
  P=[...A,2];Q=[...A,2*B+2];C=2*B+2;
 }
 const T=tri(P),U=tri(Q);
 if(Math.max(...Q)!==C||T.some((r,i)=>r[0]!==1||U[i][0]!==1||r.some((x,j)=>(x-U[i][j])%M!==0)))throw Error(String(M));
}
console.log("400 exact positive-gap witnesses.");
const limit=4300000, sieve=new Uint8Array(limit), P=[];
for(let i=2;i<limit&&P.length<262160;i++)if(!sieve[i]){
 P.push(i);for(let j=i*i;j<limit;j+=i)sieve[j]=1;
}
let G=0,where=[];
for(let i=1;i<P.length;i++)if(P[i]-P[i-1]>G){G=P[i]-P[i-1];where=[P[i-1],P[i]];}
if(P.length!==262160||P.at(-1)!==3681413||G!==148||where[0]!==2010733)throw Error("prime-gap fixture");
console.log({G,where});
```
