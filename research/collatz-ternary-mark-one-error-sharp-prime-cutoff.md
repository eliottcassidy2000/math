# The first prime cutoff that protects the 13121 ternary mark

The [width-84 linked lane](https://github.com/eliottcassidy2000/math/blob/fc1e1e34ebf717bad9ba729cbf456eaef664e389/research/collatz-width84-linked-lane-census-13121-one-square.md) uses the initial mark e≡1 mod 3, before using its full ternary read. Here ask to recover just e mod 3⁸ within that lane from prime-level Pell-square reports, with at most one arbitrary bad whole report and no exact high-precision ternary mark. Each prime row may be read once. The least possible maximum prime of such a bank is **288683**, and four rows suffice:
```
prime     square period L    reflection center c
13121          6561                  1021
65609         32805                 10289
183707        45927                 10778
288683        72171                 34825
```
This is a redundancy result in the prime-level verifier model, not an actual Collatz bound or a claim that the current verifier reads these extra primes. If the full ternary mark is already trusted, there is no missing ternary coordinate to repair.

## Upper bound: two compatible reads need not be independently injective

Use [the square clock and reflection equality](https://github.com/eliottcassidy2000/math/blob/c9705995fed01a45065ab7ecbd12fbf472f6e452/research/collatz-pell-square-shadow-reflection-orbits-and-prime-power-collisions.md). Two exponents have equal reports exactly when their difference is zero modulo the period or their sum is the reflection center modulo that period (where a center exists).

If two exponents in the lane have distinct marks mod 6561, their difference cannot vanish modulo any listed period. Their sum is 2 mod 3, so neither 13121 nor 288683 can reflect one to the other: the centers there are 1 mod 3. The other two rows separately admit reflections in the lane, but their periods share 6561 and their centers differ modulo 6561 (10289 and 10778 before reduction). They cannot both agree for the same two exponents. Thus any two different target marks differ in at least three of the four reports, which gives unique target decoding from one wrong report. The permitted candidate exponents may be enumerated modulo the joint period, or exact subset consistency can use the [two-ball CRT rule](https://github.com/eliottcassidy2000/math/blob/97bb92de552d1afa6179960a71bc9fe82013b2d8/research/ramanujan-collatz-mixed-prime-power-reflection-components-and-hidden-lifts.md).

## Lower bound: even all weaker prime rows cannot help

The square period divides (p−1)/2 if 6 is split and (p+1)/2 otherwise. Thus only p≡±1 mod 13122 can carry the last ternary digit. Below 288683 only the first three rows in the table carry it. Take a difference Δ divisible by 2187 and the full periods of all weaker rows, with v₃(Δ)=7. This is possible by an lcm; it can also include a common initial tape-address modulus with 3-adic valuation at most one. Every weaker row is then directly equal. Choose e so that 2e+Δ≡10289 mod 32805, which is always possible since 32805 is odd. Reduction modulo 3 forces e≡1; f=e+Δ lies in the same lane. This choice can even honor any compatible named tape residue whose overlap with 32805 divides 3 (as for the initial integrality and dyadic moduli). Both exponents can be taken positive by translation by the full clock. They have different target marks but agree at 65609 by reflection, so the whole bank below 288683 differs in at most two reports. A single adversarial error can produce the same observation from either exponent. This proves sharpness of the prime cutoff. An analogous difference also makes the distance of the winning bank exactly three.

## Short prime-level replay

```js
function isPrime(n){
 if(!(n%2))return n===2;
 for(let d=3;d*d<=n;d+=2)if(!(n%d))return false;
 return n>1;
}
for(let k=1;13122*k-1<=288683;k++)for(const sign of [-1,1]){
 const p=13122*k+sign;if(p>288683||!isPrime(p))continue;
 let x=7,y=2,L=0,c=null;
 do{
   if(x===7&&y===p-2)c=L;
   [x,y]=[(49*x+120*y)%p,(20*x+49*y)%p];L++;
 }while(x!==7||y!==2);
 if(L%6561===0)console.log(p,L,c);
}
```

The carrier is a shared exponent; the mark is its last ternary digit or the whole 3⁸ address, not an independent local quotient per prime. The noise model is distinct rational prime reports, not repeated evaluations or higher precision at one prime.
