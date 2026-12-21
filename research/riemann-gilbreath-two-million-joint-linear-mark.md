# One joint linear mark for the two-million bottleneck

At 20,831,761, [Cauchy's exact safe grid](./cauchy-gilbreath-two-million-sharp-edge-two-magnitude-marks.md) concerns a=d[151] and b=d[156]. Under the empirical cap and parity profile, a is even in [0,12], b is odd in [1,5], and the safe pairs are (4,3), (6,1), (6,3), (8,3), (12,3). The actual pair is (6,1).

The single Boolean comparison **a−3b=3** leaves exactly (6,1) and (12,3), both safe. It does not determine the two drivers separately. Zero marks fail by the cited min-plus replay. A single linear half-space test cannot certify the actual pair: (6,1) is the midpoint of the unsafe pairs (4,1) and (8,1), so any half-space containing the actual point contains at least one of those. Among equalities through the actual point that leave more than one pair, a−3b=3 is the unique successful line (check the four other safe pairs; the lines to (4,3), (6,3), (8,3) also contain (2,5), (6,5), (10,5), respectively).

There is also a least-modulus variant. Normalize x=a/2 and y=(b−1)/2 to remove the parity already known. The minimum modulus of a single affine congruence through (3,0) that certifies safety is **10**. One test is x−3y≡3 mod 10, selecting the same two pairs. The following exhaustive check covers all coefficients, including nonunits, in each smaller modulus.

```js
const safe=new Set(["2,1","3,0","3,1","4,1","6,1"]);
const grid=Array.from({length:7},(_,x)=>[0,1,2].map(y=>[x,y])).flat();
const counts=[];
for(let q=2;q<=10;q++){
 let count=0;
 for(let u=0;u<q;u++)for(let v=0;v<q;v++){
  const fiber=grid.filter(([x,y])=>(u*(x-3)+v*y)%q===0);
  if(fiber.every(p=>safe.has(p.join(","))))count++;
 }
 counts.push(count);
}
if(String(counts)!=="0,0,0,0,0,0,0,0,4")throw Error("audit failed");
```

This arithmetic tensor comparison compresses the report, not the physical observations: computing it still involves two old drivers. Neither the comparison nor the safe grid certifies the empirical cap profile or general prime renewal.
