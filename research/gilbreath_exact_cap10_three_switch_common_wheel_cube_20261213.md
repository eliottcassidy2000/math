# Exactly three independently erased prime labels at raw gap cap ten, with a common wheel

**Computer-assisted exact extremum.** Consider raw-gap-10 offset words with independently switchable interior labels, such that changing any one label leaves the *entire first integer difference row* of the normalized gap tape unchanged. Both adjacent exterior gaps must exist at each switch. Require their union of all labels to be admissible (one common residue translation per prime). At most **three** labels can switch; three can switch in a span of **226**, and no smaller span works for three. Thus the largest such common-wheel cube has eight members. This does not assert an upper bound for cubes whose corners are admissible separately but whose union is not, or for coupled switches.

Read the [one-cut box and two-switch example](https://github.com/eliottcassidy2000/abstract-structures/commit/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0) and the [residue-tree distinction](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) first.

## Why this is an interval scheduling problem

Moving one label and retaining D of its normalized gap tape forces the two incident gaps to swap, and the two adjacent exterior gaps to equal their midpoint. Mod 3 and raw cap ten leave the two union boxes
```
A = {0,4,6,10,12,16}     (select exactly one of 6,10)
B = {0,8,14,18,24,32}    (select exactly one of 14,18).
```
For independent switches with fixed alternatives, their moved labels must be at least three label indices apart. At distance one, the second switch changes a gap in the first required swap, changing the necessary displacement. At distance two it changes an exterior midpoint gap for the first switch while leaving the midpoint unchanged. Both contradict first-cut erasure for all corners. At distance three the boxes share one outer gap and must have the same type; their start separation is 12 for A, 24 for B. Otherwise their closed intervals may at most touch at an endpoint or be disjoint.

For fixed wheel W, put units in ascending order in each region separated by a gap >10. The units between two separated boxes can be used as filler; crossing between regions is impossible even with skipping. Thus scan the unit line in each region, carrying the best score of boxes already completed and the best score of a chain of adjacent same-type boxes ending at a shared outer gap. For the upper bound use W=30030: the maximum is three, versus seven at W=2310. The larger wheel W=9699690 (through 19) still admits triples but imposes shortest span 226. The replay enumerates their 44 marked placements by exact compatibility of interval ends, including overlap of one shared gap and both orientations.

## Attainment with every prime tested

Take the fixed offsets
```
0,4,12,16,24,30,40,46,52,60,76,84,94,102,112,114,124,132,142,150,160,166,172,180,184,192,202,210,214,222,226
```
and choose independently one point from each pair
```
{6,10}, {66,70}, {216,220}.
```
The overall span is 226, all eight words have raw gaps in {2,4,6,8,10}, and their first normalized difference rows agree. The union has 37 labels and misses a residue modulo each prime through 37. All larger prime moduli are automatic. A representative start on the 19-wheel is 231937. This is a common-wheel statement; if using Dickson to realize any specific corner as consecutive primes, impose compositeness of all its skipped labels by CRT. It does not realize every corner at the same start as consecutive primes.

## Reproducible finite upper bound and shortest span

```js
const T=[[0,4,6,10,12,16],[0,8,14,18,24,32]], outer=[4,8];
function verify(W,triples=false){
  const gcd=(a,b)=>b?gcd(b,a%b):a,U=new Uint8Array(W),V=[];
  for(let x=1;x<W;x+=2)if(gcd(x,W)===1){U[x]=1;V.push(x)}
  const i=V.findIndex((x,j)=>x-(j?V[j-1]:V.at(-1)-W)>10);
  if(i<0)throw Error('no cut');
  let A=[],best=0,count=0,span=Infinity;
  function region(){
    const dp=new Map(),over=[new Map(),new Map()], boxes=[];
    let sofar=0;
    for(const x of A){
      sofar=Math.max(sofar,dp.get(x)||0);best=Math.max(best,sofar);
      for(let t=0;t<2;t++)if(T[t].every(d=>U[(x+d)%W])){
        const len=T[t].at(-1),num=1+Math.max(sofar,over[t].get(x-len+outer[t])||0);
        over[t].set(x,num);dp.set(x+len,Math.max(num,dp.get(x+len)||0));
        if(triples)boxes.push([x,t,x+len]);
      }
    }
    const compatible=(a,b)=>b[0]>=a[2]||(a[1]===b[1]&&b[0]===a[2]-outer[a[1]]);
    for(let i=0;i<boxes.length;i++)for(let j=i+1;j<boxes.length;j++)
      if(compatible(boxes[i],boxes[j]))for(let k=j+1;k<boxes.length;k++)
        if(compatible(boxes[j],boxes[k])){count++;span=Math.min(span,boxes[k][2]-boxes[i][0]);}
  }
  for(let j=0;j<V.length;j++){
    const k=(i+j)%V.length,x=V[k]+(k<i?W:0);
    if(A.length&&x-A.at(-1)>10){region();A=[]} A.push(x);
  }
  region();return [best,count,span];
}
for(const [W,want] of [[2310,7],[30030,3],[9699690,3]]){
  const z=verify(W,W===9699690);
  if(z[0]!==want||(W===9699690&&(z[1]!==44||z[2]!==226)))throw Error(z);
  console.log(W,z);
}
```

## Genuine three-way arithmetic interaction

Even the smallest maximal switch cube is not a product distribution in the singular-series weights. Compare weights relative to no switches, using bits A, B, C in order from left to right (A is the least significant bit). The exact relative weights are
```
1/1, 359856/192907, 3655/4347, 18454095/11697179, 4617/10208, 3213/3952, 6783/18400, 30345/45448
```
The multiplicative third interaction, W111 W100 W010 W001 /(W110 W101 W011 W000), equals **4000/3993**. If any model had only single and pair factors this ratio would be 1. The only nontrivial local third factors are 4000/3993 at 37, 219520/219501 at 59, and its reciprocal at 61. Thus the latter two cancel exactly. Compute each relative local weight as the ratio of p−nu_p, where nu_p is the number of occupied residues of a corner. All corners have 34 labels, so the standard normalizing factors cancel; for p>226 all occupied residues are distinct and equal in count. This is an arithmetic singular-series identity, not an unconditional frequency law for actual prime tuples.
