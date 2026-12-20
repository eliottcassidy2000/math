# A joint Gilbreath prime panel that survives one missed test

The [shared twenty-three-prime panel](https://github.com/eliottcassidy2000/math/blob/e76e009db21503a0bdee9fccde71c58a0940eac3/research/lagrange-gilbreath-shared-wheel-191-seams-and-global-two-edits.md) serves 191 coarse local unit-apex seams and a rooted row-110 two-edit family. Requiring **two distinct rejecting primes for each false completion** gives the following exact optima:

| Coverage under one missed test | Minimum tests | Least possible largest test prime |
|---|---:|---:|
| The 191 local seams only | 61 | 6,521,833 |
| Local seams + rooted odd lane and cap | **70** | **6,521,833** |
| Local seams + the entire rooted row 110 | **71** | **6,521,833** |

The local corpus retains endpoint primes, bands and parity. The rooted corpus is the [opposite-toggle two-edit family conditioned on passing mod 3](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md), with starting and ending primes fixed. Mod 3 is a **prior guaranteed screen for the rooted family**, not the optional test whose loss is being modeled there. The 10 false lane-and-cap completions or 17 exact-row false completions from that family are appended to the same 598 local rejection lists. No periodicity is assumed for competing completions; there is no guarantee for more rooted edits.

## Exact bounds from disjoint residual demands

Every list with exactly two rejecting primes forces both. This forces 49 primes under lane-and-cap coverage and 50 for exact row coverage. Remove forced primes from each list and reduce its demand. In each problem we exhibit 15 pairwise disjoint remaining lists with total positive demand 21. Thus the minima are at least 49+21 and 50+21; the explicit panels below attain both. The local rejection list {3, 6,521,833} forces the largest prime and makes tolerance of two missed distinct tests impossible. The extra prime **75,821** is forced in the exact-row problem by a candidate rejected only by {5, 75,821}.

## Replay

Obtain the 598 lists in exactly the order of [the joint local census](https://github.com/eliottcassidy2000/math/blob/01ecf462f5ba69e98afecc68f0b3ce208a66a5ea/research/hadamard-gilbreath-joint-period-seam-arithmetic-panels.md): run its `census()` and set `F=census().bad.map(x=>x[4])`. The rooted lists below are the factors in the all-distance replay, in scan order. Indices start at zero in the ordered concatenation. The check verifies lower witnesses and explicit upper coverage without needing a search log.

```js
const R=[[17,43,2593],[5,19,67,1489,379097],[5,7,11,19,67,103,151,239,1489,12553,379097],[19,67,1489],[19,67,151,1489,12553],[7,11,19,67,103,151,239,1489,12553],[5,75821],[17,101,1171,1409,1427],[71,1409,1427,28319],[13,154667],[47,179,239],[67,317,6343,30011],[761,1237,2251,3659],[1223,2549],[7,43,10357],[47,83,113,587,37561],[5,47,83,113,587,37561,124703]];
const C=[[17,101,1171,1409,1427],[71,1409,1427,28319],[13,154667],[47,179,239],[67,317,6343,30011],[761,1237,2251,3659],[1223,2549],[7,43,10357],[47,83,113,587,37561],[5,47,83,113,587,37561,124703]];
const lanePanel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,67,71,107,113,179,193,223,229,313,317,367,383,439,761,859,1223,1237,1259,1409,1567,2137,2153,2549,2593,2791,2857,4751,10723,17903,21871,31541,41911,59659,84913,85439,98869,129671,154667,232003,269749,274187,310867,660503,681997,689629,694391,844523,1503037,1556371,1704919,2291801,2433727,3913093,6521833];
const exactPanel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,67,71,107,113,179,193,223,229,313,317,367,383,439,761,859,1223,1237,1259,1409,1567,2137,2153,2549,2593,2791,2857,4751,10723,17903,21871,31541,41911,59659,75821,84913,85439,98869,129671,154667,232003,269749,274187,310867,660503,681997,689629,694391,844523,1503037,1556371,1704919,2291801,2433727,3913093,6521833];
function check(root,panel,bounds,ix){
 const U=F.concat(root),forced=new Set(U.filter(x=>x.length===2).flat());
 if(F.length!==598||forced.size!==bounds[0])throw Error("mandatory");
 const used=new Set();let demand=0;
 for(const i of ix){
  const A=U[i].filter(p=>!forced.has(p)),b=2-(U[i].length-A.length);
  if(b<1||A.some(p=>used.has(p)))throw Error("packing");
  for(const p of A)used.add(p);demand+=b;
 }
 if(demand!==21||panel.length!==bounds[1]||forced.size+demand!==panel.length||
    new Set(panel).size!==panel.length||Math.max(...panel)!==6521833)throw Error("bounds");
 const P=new Set(panel);for(const A of U)if(A.filter(p=>P.has(p)).length<2)throw Error("loss");
 if(!F.some(A=>String(A)==="3,6521833"))throw Error("ceiling");
}
check(C,lanePanel,[49,70],[601,288,252,146,549,327,302,197,586,416,603,599,602,362,291]);
check(R,exactPanel,[50,71],[608,288,252,146,549,327,302,197,586,416,610,606,609,362,291]);
```
