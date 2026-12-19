# Primitive periodic tails at a moving wedge, and an exact delayed leak

The [two-checkerboard census](https://github.com/eliottcassidy2000/math/blob/f548bc32ace176ebffcf91dc65cea780f6f7e939/research/wolfram-checkerboard-moving-seam-all-256.md) stops after four steps. That does not extend uniformly over the primitive spatial period k. Rule 39 gives a leak at exactly time 2k+2 for every k≥3, with a pulse initially at each nonnegative multiple of k.

## A traveling-pulse proof

Use j=x−t, where the stencil reads j,j+1,j+2. The Rule 39 uniform background alternates 0 and 1. On background 0, an isolated 1 yields exactly one 0 at the same j in the next row: among 001, 010, 100, only 100 emits 0. On background 1, an isolated 0 yields exactly one 1 one site to the left: among 110, 101, 011, only 101 emits 1. When pulses are spaced by at least three, no stencil sees two of them, and the output preserves their separations. This holds on a half-infinite pulse train as well as on the whole line. On both the single seed and the semi-infinite train, the defects from the uniform background at time t are precisely the original defect sites translated by −floor(t/2) in moving coordinates. The first additional defect is therefore at k−floor(t/2). It hits the seam at time 2k, but first enters the strict wedge j<0 at time 2k+2. The computation parallels a first-hit test with a separate address and arrival time. It proves no bound on the vertical Rule 30 trace or the prime-generated Gilbreath wedge.

## All-rule comparison through primitive period eight

The origin is fixed at 1, the left half starts at 0, and the right half x≥1 starts with the prescribed tail. A tail is indexed by its periodic continuation to x=0, though that periodic value need not equal the pinned 1. Counts exclude the all-zero tail. For the “all left halves” column, the reference and perturbed left half are the same arbitrary row, and the reference right half starts at zero. Only two left bits, at −2,−1, need to be varied: all earlier bits are never used by the seam recurrence in moving coordinates. Running all four initial states is consequently an exact universal test, not a sample of four left backgrounds.

| k | Primitive marked tails | Passing pairs with zero left half | Rules with a passing tail | Rules with a tail passing for all left halves | Latest failure with zero left half |
|--:|--:|--:|--:|--:|--:|
|1|1|61|61|29|4|
|2|2|141|105|76|4|
|3|6|304|99|87|8|
|4|12|640|122|111|10|
|5|30|1425|110|100|12|
|6|54|2664|122|110|14|
|7|126|5628|110|102|16|
|8|240|11116|135|118|18|

At period two, 70 rules preserve the even phase for every common left half, 22 preserve the odd phase, and 16 preserve both. For the zero left half, the numbers of rules whose *first* primitive period is 1 through 8 are 61,60,25,18,1,1,2,2; for all common left halves they are 29,56,36,18,2,1,2,2. The largest observed failure times for periods 3–8 are attained by the Rule 39 pulse train. The scan does not assert it is maximal outside those tested periods.

Distinguishing origin overwrite from a genuinely periodic seed matters. For Rule 30 the two passing primitive period-three tails have masks 2 and 4, with bit i the phase at x=i (least significant bit is x=0). Both have periodic phase 0 at the origin, so the pinned 1 is a seam edit. Neither witness conflicts with the period-ten discovery for a right half that is periodic *including* x=0.

## Replay

```js
function scan(r,k,w,context=0){
  const f=(a,b,c)=>r>>(4*a+2*b+c)&1;
  let u=context>>1,v=context&1,e=1,b=0,z=1,p=w,t=0;const seen=new Set();
  while(true){
    const s=(p<<5)|(u<<4)|(v<<3)|(e<<2)|(b<<1)|z;
    if(seen.has(s))return 0;seen.add(s);
    if(f(u,v,e)!==f(u,v,z)||f(v,e,b)!==f(v,z,k===1?p&1:(p>>1)&1))return t+1;
    const q=k===1?p&1:(p>>1)&1;
    let np=0;for(let i=0;i<k;i++)np|=f(p>>i&1,p>>((i+1)%k)&1,p>>((i+2)%k)&1)<<i;
    [u,v,e,b,z,p]=[f(u,v,e),f(v,e,b),f(e,b,b),f(b,b,b),f(z,q,p>>(2%k)&1),np];t++;
  }
}
function primitive(k,w){return !Array.from({length:k-1},(_,i)=>i+1).some(d=>k%d===0&&Array.from({length:k},(_,i)=>(w>>i&1)===(w>>((i+d)%k)&1)).every(Boolean));}
const first0={}, firstAll={};
for(let k=1;k<=8;k++){
  let pairs=0, latest=0, tails=0;
  const ok0=new Set(), okAll=new Set();
  for(let w=1;w<(1<<k);w++){
    if(!primitive(k,w))continue;
    tails++;
    for(let r=0;r<256;r++){
      const t=scan(r,k,w);
      if(t){latest=Math.max(latest,t);continue;}
      pairs++;ok0.add(r);first0[r]??=k;
      if([1,2,3].some(c=>scan(r,k,w,c)))continue;
      okAll.add(r);firstAll[r]??=k;
    }
  }
  console.log(k,tails,pairs,ok0.size,okAll.size,latest);
}
for(let k=3;k<=64;k++){
  // The proof covers all k. This register uses 32-bit bit operations.
  if(k>24)break;
  if(scan(39,k,1)!==2*k+2)throw Error("pulse");
}
```
