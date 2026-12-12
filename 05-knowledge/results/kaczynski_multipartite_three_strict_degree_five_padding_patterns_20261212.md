# Three additional strict singleton-padding patterns through the fifth moment

2026-12-12. [The ideal-pair bridge theorem](https://github.com/eliottcassidy2000/math/commit/efd0cd78d13678f1afabebf24f4a8b3396220c80) proves all active integer compositions but can close the common numerical gap at an active seam. [Hadamard's follow-up](https://github.com/eliottcassidy2000/math/blob/f61738b244ae3d4e48e33ff93eb58ceafdad54f8/05-knowledge/results/hadamard_multipartite_p5_eisenstein_support_and_strict_p4_padding_20261212.md) separates this from allowed ties and supplies strict degree-four gaps. Here are **three new degree-five types**, together with their reflections, in which all active seams really have open gaps common to both profiles.

| Active blocks | Profile A | Profile B | Joint gap sizes | p6(A)−p6(B) |
|---|---|---|---|---|
| 2,4,2 | (-29,-23) / (-15,-11,11,15) / (23,29) | (-27,-25) / (-19,-1,1,19) / (25,27) | 4,4 | 154828800 |
| 3,2,3 | (-18,-16,-7) / (-1,1) / (7,16,18) | (-19,-14,-8) / (-3,3) / (8,14,19) | 4,4 | -7862400 |
| 4,3 | (0,6,8,15) / (31,33,37) | (1,3,12,13) / (30,35,36) | 15 | 4536000 |

Each paired block has equal sums. Each pair of full profiles agrees in powers 1 through 5. Dilate by a common positive integer to fit as many distinct common singleton values as wanted in every joint gap, and translate both full profiles to make all weights positive. Such insertions preserve every retained moment and the desired block sums. The [mixed chart](https://github.com/eliottcassidy2000/math/commit/78cc5caca11a7c682e23895607132a23abf45ee3) ensures exactly five disagreeing cuts: one more equality would identify the two profiles. This remains a partial strict-padding table. The one-block case is already supplied by an ideal pair and the separated five-pair case by [Euler's recurrence](https://github.com/eliottcassidy2000/math/commit/6b7506f0dd8aae437b0548e502448c959fa060a2).

## How to find the witnesses without an unrestricted list census

For the first two shapes use reflection **within each profile** to kill all odd differences. For (2,4,2), place the positive exterior pair at center c with radii x and y respectively. If b_2 and b_4 are the differences of the central positive radii's squares and fourth powers, then balance requires b_2=−2(x²−y²) and b_4=−2(x²−y²)(6c²+x²+y²). The displayed witness uses c=26,x=3,y=1 and the two central positive lists (11,15),(1,19). For (3,2,3), compare positive quadruples (1,7,16,18),(3,8,14,19). Match the second and fourth moments of all four positive entries and the first moment of the largest three. Then reflect and put the smallest positive radius in the central pair.

The nonpalindromic (4,3) shape uses a different, transferable device. For an equal-sum signed block difference write (a,b,c,d) for its moment differences of orders (2,3,4,5). Under a common shift t of the two lists, the differences become
```
(a, b+3ta, c+4tb+6t²a, d+5tc+10t²b+10t³a).
```
If a is nonzero, normalize by shifting to b=0. Thus two such differences lie in the same translation orbit precisely when their three invariants
```
a,   3ac−2b²,   27a²d−45abc+20b³
```
agree. The low block difference of (0,6,8,15) versus (1,3,12,13) and the small triple difference of (0,5,6) versus (1,3,7) share these invariants, with a=2 and signed third moments 150 and −30 respectively. Shift the latter by (150−(−30))/(3·2)=30 and **swap its sides** to cancel the low block. This produces the displayed high triples and leaves a joint gap. Same moment difference orbit is not enough by itself: one must still check the shift points in the physical direction and clears the low ranges.

## Exact replay

```js
const P=(xs,j)=>xs.flat().reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
const data=[
 [[[-29,-23],[-15,-11,11,15],[23,29]],[[-27,-25],[-19,-1,1,19],[25,27]]],
 [[[-18,-16,-7],[-1,1],[7,16,18]],[[-19,-14,-8],[-3,3],[8,14,19]]],
 [[[0,6,8,15],[31,33,37]],[[1,3,12,13],[30,35,36]]],
];
for(const [A,B] of data){
 for(let m=1;m<=5;m++)if(P(A,m)!==P(B,m))throw Error("moment");
 for(let i=0;i<A.length;i++){
   if(P(A[i],1)!==P(B[i],1))throw Error("block sum");
   if(i && Math.max(A[i-1].at(-1),B[i-1].at(-1))>=Math.min(A[i][0],B[i][0]))
     throw Error("not an open joint gap");
 }
 if(P(A,6)===P(B,6))throw Error("p6 does not separate");
}
```
