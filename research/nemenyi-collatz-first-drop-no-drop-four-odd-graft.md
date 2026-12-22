# A four-odd graft forces first-drop/no-drop endpoint ambiguity at all depths

2026-12-22. Exact constructive lower bound on the overlap of ternary first-hit address families, not a proof of Collatz.

Let alpha=log_2(3), B_h=floor(alpha h), L_h=B_h+1. A parity path starts odd and is specified by positive block lengths a_1,...,a_h, each odd step followed by a_i-1 even steps. Its carry is C=sum_{j=0}^{h-1}3^(h-1-j) 2^(a_1+...+a_j), so the endpoint at time t=sum a_i obeys 2^t y=3^h x+C. The word has one starting class mod 2^t, and its actual endpoint class mod 3^h is C/2^t. All sufficiently large integers in that endpoint class are realized by the prescribed positive integer trajectory. The prefix slope test is equivalent to a_1+...+a_j<=B_j for each completed block; all intermediate prefixes of a block then also have slope strictly above one.

Let A_h be the set of endpoint classes of all strictly balloted words with h odds and any length t<=B_h, and F_h the set of endpoint classes of words of length L_h at which all proper prefixes are strictly balloted. For these F words, the final step is even and has slope strictly below one, so on sufficiently large lifts it is the *actual* first height drop. A words stay above their start on all positive lifts. Let I_h=A_h intersect F_h. The fact that two address families are equally sparse does not make them equal or disjoint.

## Exact injection F_k into I_(k+4)

Start with two physical branches:

    7 -> 11 -> 17 -> 26 -> 13 -> 20
    15 -> 23 -> 35 -> 53 -> 80 -> 40 -> 20

Their words are P=11101 (length 5, carry 73) and Q=111100 (length 6, carry 65), both with four odds. All prefixes of both are strictly balloted. The two endpoints coincide precisely at all legal starts related by X=2x+1, since 2*73-65=81=3^4. This is a literal affine gluing receipt. The common endpoint 20 mod81 can be extended along arbitrary further parity words by the CRT constraints.

Given any critical first-drop word W of k odds and length L_k, append W to BOTH P and Q. Let delta=B_(k+4)-6-B_k, which is 0 or 1. Then append delta extra even steps to BOTH arms. Their new lengths are B_(k+4) and L_(k+4), respectively. Every proper prefix of QW followed by the optional even stays strictly balloted: inside Q this is immediate, proper prefixes of W add positive log slope, and if delta=1 the complete W ends at global length B_(k+4), which is still rising. Only the final slope is <1. All P-arm prefixes after Q's initial cut have their times one smaller at equal odd count, so they remain strictly balloted, including at the end.

Writing h=k+4, total carries are

    C_A=3^k*73 + 2^5 C_W,
    C_F=3^k*65 + 2^6 C_W.

Thus 2C_A-C_F=3^h. The endpoint residues from the two arms agree, and their exact starting values satisfy X=2x+1 on every lift. All sufficiently large lifts of the common endpoint class then give simultaneous *physical* first drop of the larger start and no drop of the smaller start, with the same h odd steps and exactly one extra shortcut step on the larger arm. This is not a join before the larger start's first drop.

The common endpoint class y mod3^h reduces mod3^k to

    y = 2^(6-L_h) C_W = 2^(-delta) (C_W/2^L_k) mod3^k.

The last multiplier is a unit independent of W. Consequently distinct endpoint classes in F_k give distinct classes of I_(k+4), even when their words have internal collisions. Choose any representative W of each class. This proves, for every k>=1,

    |A_(k+4) intersect F_(k+4)| >= |F_k|.

It is an injection on the named endpoint address, and the actual physical lifts are explicit. In particular any established sharp asymptotic of the form |F_h|=Theta(3^h h^(-3/2) rho^h) automatically transfers to the intersection with the *same exponential and polynomial scale*, since I_h is also a subset of F_h. The proof does not require injectivity of arbitrary critical words (indeed [first collision depth 22](https://github.com/eliottcassidy2000/math/commit/72f98eae70fb6f1900d36f8b298d065825d3585e)). An earlier [ballot carry lower envelope](https://github.com/eliottcassidy2000/math/commit/d22819f53f95aab4d3036714f3a0fe8fa3cf489d) transfers in the same way.

A direct single-family version for all h>=3 uses F with all odds first and then cooling, carry 3^h-2^h, and A with its last odd shifted one place, carry 3^h-2^(h-1). The same relation X=2x+1 follows. At h=3 one example is A word 1101 and F word 11100, both ending at class 20 mod27. The four-odd graft is stronger because it takes an arbitrary whole tail address, not just this one family.

## Exact census through depth 19

Appending the final even to any full-budget A word gives F, while extending a shorter A word by its remaining cooling gives a F address after additional division by powers of two. Conversely every F word has that full-budget A predecessor. Distinct endpoint residue counts, not word counts:

| h | all no-drop A_h | critical first-drop F_h | intersection I_h |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 0 |
| 2 | 2 | 1 | 0 |
| 3 | 3 | 2 | 1 |
| 4 | 6 | 3 | 1 |
| 5 | 10 | 7 | 2 |
| 6 | 24 | 12 | 3 |
| 7 | 67 | 30 | 7 |
| 8 | 137 | 85 | 19 |
| 9 | 378 | 173 | 37 |
| 10 | 768 | 476 | 99 |
| 11 | 2128 | 961 | 194 |
| 12 | 6464 | 2652 | 531 |
| 13 | 14209 | 8045 | 1598 |
| 14 | 41192 | 17637 | 3454 |
| 15 | 88157 | 51033 | 9911 |
| 16 | 253264 | 108950 | 20901 |
| 17 | 539022 | 312455 | 59486 |
| 18 | 1546178 | 663535 | 125045 |
| 19 | 4834817 | 1900470 | 355915 |

At h19 the intersection is 355,915 / 1,900,470 = 18.7277% of the first-drop address bank. It is not safe to infer a limiting proportion from this finite table.

Replay (JS, direct enumeration; B_j is computed via exact 3^j bit lengths):

```js
const expected=[[1,1,0],[2,1,0],[3,2,1],[6,3,1],[10,7,2],[24,12,3],[67,30,7],[137,85,19],[378,173,37],[768,476,99],[2128,961,194],[6464,2652,531],[14209,8045,1598],[41192,17637,3454],[88157,51033,9911],[253264,108950,20901],[539022,312455,59486],[1546178,663535,125045],[4834817,1900470,355915]];
for(let h=1;h<=19;h++){
 let M=3**h,B=Array.from({length:h+1},(_,j)=>(3n**BigInt(j)).toString(2).length-1);
 let p2=[1];for(let j=1;j<=B[h];j++)p2.push(2*p2.at(-1)%M);
 let A=new Set,F=new Set;
 function half(x){return (x+(x%2)*M)/2;}
 function rec(j,t,C){
  if(j===h){
   let y=C;for(let i=0;i<t;i++)y=half(y);
   A.add(y);if(t===B[h])F.add(half(y));return;
  }
  for(let a=1;a<=B[j+1]-t;a++) rec(j+1,t+a,(3*C+p2[t])%M);
 }
 rec(0,0,0);let I=0;for(let x of F)if(A.has(x))I++;
 if([A.size,F.size,I].join()!==expected[h-1].join())throw Error("census");
 if(h>=5&&I<expected[h-5][1])throw Error("graft");
}
```

## Structural comparisons

* [Four-vertex tournament pants](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca): keep a named closing bit separate from two visible cuffs. Here two incoming paths with equal numerical contact admit one common continuation but their first-drop classifications differ; the marked initial height and one-bit time shift are indispensable.
* [July Cayley staircase/circle gluing](https://github.com/eliottcassidy2000/math/commit/6ca7e9471dcdc1373620fd8c68ef0ab81ebcb539): the same marked object can be read through very different carriers, but an unmarked spectrum loses the involution. Here ternary projection forgets the time/height relation while the affine gluing equations retain it. This is not a Cayley spectral formula.
* [Two-square-sum wrapped stitch](https://github.com/eliottcassidy2000/math/commit/127d15d8527ebc4d317b18f41f730945189694b5): preserving a contact under lifting requires the exact named endpoint, not just a count of local admissibilities. The reduction mod3^k above makes the graft injective at that contact.
