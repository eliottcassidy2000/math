# One Eisenstein shell realizes every active fifth-moment pattern; strict fourth-moment padding

All 16 active integer block patterns through p₅ arise from a single pair of radius triples. Independently [Euler gives a general ideal-Prouhet seam construction](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6); here the seed is exactly the same Eisenstein norm that counted the tripartite book fibers. Separately, a strict joint-gap table below repairs the singleton-padding step of [the original p₄ support note](https://github.com/eliottcassidy2000/math/commit/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6): its economical common-insertion witnesses were not sufficient for strict interior singleton padding.

## Eisenstein construction at degree five

For a,b>0, put M=a²+ab+b². The six entries ±a,±b,±(a+b) have vanishing odd moments and give p₂=4M, p₄=4M². Thus two different radius lists with the same Eisenstein norm give an ideal p₅ pair when each sextuple has distinct values. Use (a,b)=(1,11) and (4,9), both of norm 133:
```
A=(-12,-11,-1,1,11,12)
B=(-13,-9,-4,4,9,13).
```
The shared-filler bank is {−10,−3,3,10}. Insert any subset into both profiles and sort. The 16 results have distinct active block-length compositions. Indeed the full bank gives five blocks of size two, and removing a filler merges the neighboring blocks with new size x+y−1. In the reduced coordinates (block length minus one), taking any subset gives exactly all compositions of five. The replay below checks the whole assertion independently, including the unchanged first five moments. This proves all active p₅ patterns with strict order before additional singleton padding.

For arbitrary placement of singleton *blocks* in the integer (nondecreasing) version, preserve the already equal cut sums. At a tight seam the upper neighbor of one list and lower neighbor of the other coincide in the common filler F. Add any required copies of F as common singletons at that cut. Each is valid in both sorted orders, and every new mark has the same exact prefix sum. At an open seam use any common filler in the open gap, after dilation if desired. Outside the active range use freely chosen common weights. This closes arbitrary singleton padding **with ties allowed** at degree five and, using Euler's ideal construction, in every degree where the requisite ideal pair and its seams exist. It does not claim strict after padding at a tight seam.

## Strict singleton padding at degree four

For every p₄ block composition up to reflection, the following alternative witnesses have strictly disjoint **joint** numeric hulls at all retained cuts. Thus after dilation, arbitrarily many distinct common singleton weights can be placed in each open gap without ties. Translation and the exact mixed-code minimum-distance argument then give the original fully general strictly increasing p₄ claim.

| Active block lengths | A | B |
|---|---|---|
| 5 | 0,4,8,16,17 | 1,2,10,14,18 |
| 4,2 | 0,5,12,19 / 21,23 | 1,3,15,17 / 20,24 |
| 3,3 | 0,4,6 / 17,22,23 | 1,2,7 / 18,20,24 |
| 3,2,2 | 0,8,11 / 55,61 / 72,74 | 2,4,13 / 56,60 / 71,75 |
| 2,3,2 | 0,3 / 6,7,14 / 16,17 | 1,2 / 4,11,12 / 15,18 |
| 2,2,2,2 | -3,3 / 19,21 / 36,44 / 58,62 | -2,2 / 16,24 / 39,41 / 57,63 |

The key three-block witness uses centers 58 and 73 after a changing triple. Differences of their squared radii and center-weighted differences pay the triple's p₂ and p₃ changes; the p₄ constraint was checked independently below. The separated low-to-high intervals, not simply the flattened list's sortedness, are what permits the strict padding.

```js
const P=(a,j)=>a.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
const sorted=a=>a.slice().sort((x,y)=>x-y);
const A=[-12,-11,-1,1,11,12],B=[-13,-9,-4,4,9,13],F=[-10,-3,3,10];
const patterns=new Set();
for(let mask=0;mask<16;mask++){
 const f=F.filter((_,i)=>mask>>i&1),x=sorted(A.concat(f)),y=sorted(B.concat(f));
 for(let j=1;j<=5;j++)if(P(x,j)!==P(y,j))throw Error("p5");
 if(P(x,6)===P(y,6))throw Error("p6 must separate");
 let dif=0,last=0,blocks=[];
 for(let i=0;i<x.length;i++){dif+=x[i]-y[i];if(!dif){blocks.push(i+1-last);last=i+1;}}
 if(blocks.length!==f.length+1||blocks.some(b=>b<2))throw Error("cuts");
 patterns.add(blocks.join(","));
}
if(patterns.size!==16)throw Error("compositions");
for(const [a,b] of [[[[0,4,8,16,17]],[[1,2,10,14,18]]],[[[0,5,12,19],[21,23]],[[1,3,15,17],[20,24]]],[[[0,4,6],[17,22,23]],[[1,2,7],[18,20,24]]],[[[0,8,11],[55,61],[72,74]],[[2,4,13],[56,60],[71,75]]],[[[0,3],[6,7,14],[16,17]],[[1,2],[4,11,12],[15,18]]],[[[-3,3],[19,21],[36,44],[58,62]],[[-2,2],[16,24],[39,41],[57,63]]]]){
 for(let j=1;j<=4;j++)if(P(a.flat(),j)!==P(b.flat(),j))throw Error("p4");
 for(let i=0;i<a.length;i++){
  if(P(a[i],1)!==P(b[i],1))throw Error("block");
  if(i&&Math.max(a[i-1].at(-1),b[i-1].at(-1))>=Math.min(a[i][0],b[i][0]))throw Error("joint gap");
 }
}
```
