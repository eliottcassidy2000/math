# The square-sum exit separates 144 from 1440, and two kinds of primitive join

Apply the [directed square-sum port test](https://github.com/eliottcassidy2000/math/blob/2398e5667d38eb7610a89113423e2b7c8242c5e3/research/collatz-485-square-sum-edge-return-91.md) to the [shortest equal-budget joins at gaps 144 and 1440](https://github.com/eliottcassidy2000/math/blob/dc5ab814bcb551dc97cb149405137e1eec873163/research/collatz-144-1440-equal-budget-join-depth-seam-tradeoff.md). Here primitive means both starting labels are prime to 3, so that each can have an odd predecessor. The minimum lengths and budgets are as in the cited join result.

| Gap and join restriction | First square-root mark, primitive plus rail | Directed exit | Halvings on that exit |
|---|---:|---|---:|
| 144, shortest budget (3,13) | 204 | 35045 → 6571 | 4 |
| 1440, shortest budget (4,18) | 11334 | 128084309 → 375247 | 10 |
| 1440, shortest two-mark budget (6,21) | 1230 | 1274021 → 238879 | 4 |

The first-exponent thresholds in the last column are also exact, independently of minimizing the square root. Thus allowing two more odd steps before the 1440 join lowers the square-exit exponent back to four, even though the shorter three-mark join cannot. **None of these shortest-budget word families has a square-sum exit on the minus rail**, at any exit exponent.

## Exact terminal test

Let y be the common join terminal, z its next odd site, h the exit halving count, and q the positive even square root of y+z. On sign s=±1 put B=2^h and D=B+3. Then

    y=(Bq²−s)/D,   z=(3q²+s)/D.

For the plus rail the normalized terminal residues are: y=26 mod 27 at gap 144; y=62 or 71 mod 81 for shortest-budget gap 1440; and y=458,224,602,440 mod 729 at its shortest two-mark budget. The last four arise from the three-step common prefix being 111, 112, 121 or 211, respectively. They follow by solving 2^H y=C mod 3^r from the backward offset C of each word; the terminal is odd. The minus rail negates these residues. Every plus class has y=2 mod 3 and every minus class has y=1 mod 3.

For plus, odd h is impossible because D=2 mod 3 and requiring (3q)²=−3 mod D would contradict the Jacobi symbol. For even h the denominator poses no obstruction: B is a unit square mod D, so taking q congruent to the inverse of 2^(h/2) works. Then the sole other condition (apart from evenness) is that y+(3y+1)B^(−1) be a square modulo 3^r; CRT combines it with the denominator test. The respective even exponent classes are 4,10 mod 18 for gap 144, and {10,28,46,52} or {16,34,40,52} mod 54 for the shortest 1440 families. At the six-step budget the first h for the four listed terminal classes is 4,10,10,10. The displayed primitive witnesses show these groupwise minima are attained.

For minus, odd h would force q²=2 mod 3, since y=1 mod 3. Even h would require (3q)²=3 mod D, but D=7 mod 12, so (3/D)=−1. This obstruction holds whether or not the starts are primitive.

## Why the 485 exit is a real overlap but not a primitive one

If primitivity is dropped, the first gap-144 exit is *485 → 91*, the exact edge from the old four-start bank. The two gap-144 starts there are 147141 and 146997, both divisible by 3; the old four-start bank at that very target is primitive. More strongly, the old bank always requires y=80 mod 81. In the gap-144 words, the first starts are (8192y−313)/27 and (8192y−4201)/27. Both are divisible by 3 precisely at y=80 mod 81 within y=26 mod 27. Thus the two marked join shapes can share an ordinary terminal but **cannot share one at which both shapes are primitive**, regardless of outgoing edge. The fifth-split square-mark condition is another named interface and is not inferred by sharing this port.

The finite minimum-root checks can be reproduced without factoring large numbers. For each row below, enumerate the even q up to the listed bound. The integer condition D | 3q²+1 implies D<=3q²+1, bounding h for the entire scan. Keep exactly the following outputs (y,z,h,q):
```js
const tests=[
 [27,[26],24,false,["485,91,4,24"]],
 [27,[26],204,true,["35045,6571,4,204"]],
 [81,[62,71],11334,false,["128084309,375247,10,11334"]],
 [729,[458,224,602,440],1230,false,["1274021,238879,4,1230"]]
];
for(const [mod,classes,Q,primitive,want] of tests){
 const hit=[];
 for(let h=2;2**h+3<=3*Q**2+1;h+=2){
   const B=2n**BigInt(h),D=B+3n;
   for(let q=2n;q<=BigInt(Q);q+=2n){
     const v=B*q*q-1n;if(v%D)continue;
     const y=v/D;
     if(!classes.includes(Number(y%BigInt(mod)))||(primitive&&y%81n===80n))continue;
     hit.push(String([y,(3n*q*q+1n)/D,h,q]));
   }
 }
 if(String(hit)!==String(want))throw Error([mod,hit,want]);
}
```
The primitive starts in the two large displayed witnesses are respectively 414525099797, 414525098357 and 3665042095, 3665040655; all are units modulo 3. The proof classifies these named ports, not arbitrary joins or cycles.
