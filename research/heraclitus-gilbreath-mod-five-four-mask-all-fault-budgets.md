# Four mask bits modulo five: the exact read budget at every distance

The [five-report modulus-five bank](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md) handles one wrong report. Keep its full address range 0≤s≤15 and allow repeated physical reports, each using any guarded subset of the four factors max(1,s+1−4j) for j=0,1,2,3. A mask's report is the product of the selected factors associated to its set bits, reduced modulo five. With e known erasures and t arbitrary wrong reports, the exact minimum length is
```
ceil(5(2t+e+1)/3).
```
This includes the possibility of zero reports. In particular two wrong reports need nine, and one wrong report plus one erasure needs seven. The theorem concerns fixed prepared banks, not adaptive reads or occurrence of a prime mask.

**Lower bound.** Number masks 0 through 15, low bit at j=0. Consider five pairs:
```
(0,2), (0,4), (3,11), (1,6), (4,5).
```
One allowable row separates at most three of these five. Every bank that attains distance D must separate each pair at least D times, so its length is at least ceil(5D/3). The bound includes rows using zero factors; checking only units in this argument would not suffice. An exact certificate for the row claim follows directly from fixed factors and enumerates only 256 physical row choices.

**Upper bound.** At distance 1 use factor rows (3,4,1,1) and (1,1,3,4). They separate the two disjoint bit pairs because the two-bit products are 1,3,4,2. At distance 3 use the five rows from the cited bank. Delete one row from it for distance 2 using four reports. For D=3a+r with r=0,1,2, concatenate a copies of the distance-three bank with the corresponding remainder bank. Distances add as lower bounds, and the total length is ceil(5D/3). Finally the exact error-and-erasure criterion is D=2t+e+1: erasures can hide e differing coordinates and t lies on each side can hide another 2t; conversely if more coordinates differ, the two explanations cannot both fit. No extra algebraic assumptions enter.

```js
const B = [[0,2],[0,4],[3,11],[1,6],[4,5]];
const report=(f,m)=>f.reduce((v,x,j)=>v*((m>>j&1)?x:1)%5,1);
let max=0;
for(let s=0;s<16;s++) for(let g=0;g<16;g++) {
  const f=Array.from({length:4},(_,j)=>(g>>j&1)?Math.max(1,s+1-4*j)%5:1);
  max=Math.max(max,B.filter(([x,y])=>report(f,x)!==report(f,y)).length);
}
if(max!==3) throw Error("lower-bound certificate");
function distance(bank) {
  let d=bank.length;
  for(let x=0;x<16;x++) for(let y=x+1;y<16;y++)
    d=Math.min(d,bank.filter(f=>report(f,x)!==report(f,y)).length);
  return d;
}
const R1=[[3,4,1,1],[1,1,3,4]];
const R3=[[3,4,1,1],[2,3,4,1],[4,1,1,2],[1,1,3,4],[1,2,3,4]];
if(distance(R1)!==1||distance(R3.slice(1))!==2||distance(R3)!==3)
  throw Error("upper-bound certificate");
```

This also gives the exact fractional read cost per unit distance, 5/3. The five witness pairs play the role of a nonuniform cut test, rather than testing only the four single-bit differences. For the different problem of optimizing the modulus at one-error budgets, see the [three- and four-read thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md).
