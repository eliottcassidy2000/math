# The two winning Collatz tapes never have square parameter, but realize both 47 seams

Combine the [fixed winning length-32 tapes](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md), the [exact rung-nine seed](https://github.com/eliottcassidy2000/abstract-structures/blob/40bb1cf949117540a422c682fe6c3cc62794117f/concepts/guarded-computation/collatz-fixed-square-joins-least-seed-and-length-66.md), and the [signed 47 square-chord result](https://github.com/eliottcassidy2000/math/blob/88a43f09fa16d169f4a8b0ea4d62d0fe9e3bb064/research/littlewood-collatz-shifted-square-chords-signed-47-wedge.md). The two genuine square-marked joins rule out the square seed parameter, but do not rule out the seven-band table seam. In fact the seam can occur on **either** sign, on different exact seeds with both joins. Here the plus/minus label on a seam refers to the page rail, not to which rail supplies the two joins (those are on the plus rail).

## 17 forbids a square seed, at every rung

Write J=3²⁰, P=14755320499, K=92064214136. For the fixed pair, the shared Pell representation is B=8^k m=(8Jv²+K)/P, u²−6v²=−5. At 17, K=0 and P≡6, so B≡6v² mod 17. The coefficient 6 is a nonresidue. Also v≠0 mod 17, since u²≡−5≡12 would be impossible. As 8 is a square mod 17, **every permitted m is a nonzero nonsquare mod 17**. This uses no assumption about the sizes of the two matched square values and excludes a square m for the whole fixed Pell family.

More directly, in a window with times 3i+2 and 3i+6, translated heights are 16Z and 9Z with Z=2^(3(k−i−2))·3^(2i+2)·m. This is a nonsquare modulo 17 as both 2 and 3^(2i+2) are squares modulo 17. Their sum 25Z is therefore never a square for any of these windows, regardless of the parity of i.

## But both raw seam signs occur on exact paired seeds

The table moduli for the same window are M_s=64Z−39s, N_s=36Z−19s, so 9M_s−16N_s=−47s. The gcd is 47 exactly when Z is 41 mod 47 on the plus side or 6 mod 47 on the minus side. As i advances by one, Z multiplies by 9/8≡7, a square of order 23. Since 41 and 6 are in opposite squareclasses, a single seed cannot have both signs of that seam in these windows. It can have either sign on different seeds.

Put e₀=913255972559893, T=(P−1)2²⁶ and set e=e₀+jT, j≥0. On the clock u+v√6=(1+√6)(5+2√6)^e, this fixes the P-integrality test and B≡8⁹ mod 2³⁰, hence k=9 and m≡1 mod 8. For the latter test it suffices to fix the clock modulo 2²⁷, and U≡1 mod 2 ensures U^(2²⁶)≡1 mod 2²⁷. Reducing the formula at 3²⁰ gives the fixed ternary cylinder. Conversely on this cylinder the two raw sums for the named tapes are 4v² and 6v²−5=u²; the [original affine computation](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md) verifies that both smaller positive rivals and their incoming edges are genuine above the original base. Every j here exceeds that base.

Since T≡5 mod 23 and U has period 23 mod 47, the following is the exact seam ledger in one period. For the four disjoint windows of the original square-stencil parity, discard the two even-i entries:
```
j≡1 mod 23: i=7, + rail
j≡4 mod 23: i=1, - rail
j≡6 mod 23: i=1, - rail
j≡9 mod 23: i=7, + rail
j≡12 mod 23: i=2, + rail
j≡16 mod 23: i=3, + rail
j≡17 mod 23: i=3, + rail
j≡21 mod 23: i=2, + rail
```
For example j=1 gives a plus seam at times 23 and 27 and j=4 a minus seam at times 5 and 9, with both original length-32 joins present in either case. These enormous seeds are specified by exact positive Pell exponents, not local candidates.

## Both signs give 27 full bands and seven eighth-wedge bands

All Z here exceed 1000. When gcd=47, put L=M_sN_s/47. For a common product ab, equal entries occur in bands hL≤ab<hL+N_s. Since 26.4<47N_s/M_s<26.5, the maximum candidate h is at most 26 in the full square and 6 in the central eighth wedge. For any positive h in those ranges take a=floor(sqrt(hL)), b=ceil(hL/a); b≤a+2 and ab−hL<a<N_s. In the full range a≤0.993N_s, and for h≤6 it is at most 0.477N_s. These margins place b within N_s−1 or (N_s−1)/2 respectively. The h=0 band is populated by (1,1). With gcd 1 the first wrapped band is beyond the board. A table band is not an extra orbit join, and none of this changes the separate third-join exclusion.

## Exact replay

```js
const P=14755320499n,J=3n**20n,K=92064214136n,e0=913255972559893n,T=(P-1n)*2n**26n,Q=2n**30n;
const mod=(x,m)=>(x%m+m)%m;
function clock(e,m){let a=1n,b=1n,c=5n,d=2n;for(;e;e>>=1n){if(e&1n)[a,b]=[mod(a*c+6n*b*d,m),mod(a*d+b*c,m)];[c,d]=[mod(c*c+6n*d*d,m),mod(2n*c*d,m)];}return [a,b];}
const table=[];
for(let j=0n;j<23n;j++){
 const e=e0+j*T,[,v]=clock(e,P),[,w]=clock(e,Q),[,t]=clock(e,47n);
 if(mod(8n*J*v*v+K,P)||mod(8n*J*w*w+K-P*8n**9n,Q))throw Error("exact rung");
 let B47=mod(3n*(8n*J*t*t+K),47n),f=42n;
 for(let i=0;i<8;i++){
   const z=mod(f*B47,47n);
   if(z===41n||z===6n)table.push([Number(j),i,z===41n?"+":"-"]);
   f=mod(f*7n,47n);
 }
}
if(JSON.stringify(table)!=="[[1,7,\"+\"],[4,1,\"-\"],[6,1,\"-\"],[9,7,\"+\"],[12,2,\"+\"],[16,3,\"+\"],[17,3,\"+\"],[21,2,\"+\"]]")throw Error("seam ledger");
```

Atlas links: [the raw-label phase fence](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md) separates squareclass before recentering; [the clean 19 seam](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-off-row-raw-square-chords-one-dyadic-level.md) separates a prime's presence from the full lifted condition; [the modular phase compilation](https://github.com/eliottcassidy2000/math/blob/502ecadf9898e70d49e309b0a44ec72b943f0967/research/collatz-third-square-join-marked-prefix-congruence.md) keeps the precise common mark before testing a secondary prime.
