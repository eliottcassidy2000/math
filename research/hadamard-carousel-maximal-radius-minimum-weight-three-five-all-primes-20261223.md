# Lap 113: minimum weight at maximum symmetry-breaking robustness, exact 3→5 transition

Cursor 000052; operational source excluded. Independent combinatorial coding and tournament automorphism geometry. Three roots: [Berggren harmonic quartet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-harmonic-quartet-first-split-petersen-axis.md), [balanced Walsh cell completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-dyadic-walsh-cell-completion.md), [colex ruler, Euclid](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc). 

**Theorem.** In ANY prime-carousel tower whose innermost odd prime p≥5, on N vertices, the minimum number of black sites among colorings of maximal fault radius r=(p−1)/2 is exactly rN/p. This holds at every depth and every sequence of outer prime carousels. The lower bound is immediate from each innermost p-block: radius r requires at least r black sites in that block. The upper with that same weight is a genuine construction. At p=3 it fails already for an outer ternary block (all bottom weight-one colorings belong to the same orbit, so three such children cannot break outer rotation). This strengthens the exact rigidity and minimum-weight result by Euclid.

If p=1 mod4, lap112's squares and nonsquares both have weight r, radius r and orbit distance r. Its two-type induction preserves the weight exactly at every outer layer.

For p=3 mod4, p≥7, we exhibit five cyclic orbit types of weight r with pairwise cyclic Hamming distance at least 2r/3. Given these A,B,C,D,E at the bottom, the first outer carousel uses the three types A,B,C once each, remaining sites type A, or A,D,E once each, remaining sites type A. To make all child orbits equal costs at least r because for any target orbit the sum of distances to each displayed triple is at least half the sum of pairwise distances, ≥r. Each child individually remains radius r. These two new orbit types differ in at least two positions under any cyclic shift (B,C never occur in second), so their orbit distance≥4r/3≥r. They also have equal minimal weight. Apply lap112's two-type induction thereafter, preserving that weight and radius. If there is no outer layer a base weight r suffices.

## Five-code existence for every p=3 mod4, p≥7
For large p choose five independent uniform r-subsets of Z/p. For a pair and shift, intersection is hypergeometric mean r²/p<r/2. Distance failure (<2r/3) requires intersection >2r/3, or for the integer cap at least 2r/3−1. Hoeffding's sampling-without-replacement bound gives failure probability ≤exp(−2(r/6−1)²/r). Over all ten pairs and p shifts, 10p times this bound is <1 for p≥500: exponent≥(p−1)/36−2/3, verify at500 and monotone thereafter. Thus existence without any primality assumption for that range.

For the 49 primes p=3 mod4 in [7,500), exact cyclic intersection checks produced five sets each. The largest number of attempted candidates after the explicit first three primes was 66. Reproduction: initialize the following masks for p=7,11,19: [7,11,13,19,21], [31,199,301,307,341], [511,3647,4039,5851,10987], each with bit i marking site i. For later primes the deterministic greedy generator (JavaScript 32-bit unsigned shifts) finds the certificate:
```js
let s=p*2654435761>>>0;
function rand(){s^=s<<13;s^=s>>>17;s^=s<<5;return s>>>0}
let S=[], r=(p-1)/2, cap=Math.floor(r-Math.ceil(2*r/3)/2);
while(S.length<5){
 let a=Array.from({length:p},(_,i)=>i);
 for(let i=0;i<r;i++){let j=i+rand()%(p-i);[a[i],a[j]]=[a[j],a[i]]}
 a=a.slice(0,r).sort((x,y)=>x-y);
 if(S.every(b=>{
   let c=Array(p).fill(0);
   for(let x of a)for(let y of b)c[(x-y+p)%p]++;
   return Math.max(...c)<=cap;
 }))S.push(a);
}
```
Exact check table (p: maximum observed overlap / allowed cap, attempts):
7:2/2,0; 11:3/3,0; 19:6/6,0; 23:7/7,66; 31:10/10,6; 43:14/14,7; 47:15/15,13; 59:19/19,6; 67:22/22,6; 71:23/23,6; 79:25/26,5; 83:27/27,5; 103:33/34,5; 107:35/35,5; 127:40/42,5; 131:41/43,5; 139:45/46,5; 151:48/50,5; 163:51/54,5; 167:53/55,5; 179:56/59,5; 191:59/63,5; 199:61/66,5; 211:63/70,5; 223:69/74,5; 227:70/75,5; 239:73/79,5; 251:75/83,5; 263:80/87,5; 271:82/90,5; 283:87/94,5; 307:90/102,5; 311:91/103,5; 331:99/110,5; 347:101/115,5; 359:107/119,5; 367:108/122,5; 379:112/126,5; 383:116/127,5; 419:123/139,5; 431:128/143,5; 439:130/146,5; 443:131/147,5; 463:137/154,5; 467:140/155,5; 479:138/159,5; 487:140/162,5; 491:143/163,5; 499:143/166,5.
Each accepted block is checked against every cyclic shift; no probabilistic assumption about the small witnesses. Thus this is a finite-certificate plus uniform existence proof. It settles the minimum-weight/max-radius tradeoff for every innermost prime≥5 regardless of higher layers. At bottom3, weight orbit recursion (Euclid) and radius1 remain the special case. Not an arbitrary tournament distinguishing-number or Fermat-prime cutoff theorem.
