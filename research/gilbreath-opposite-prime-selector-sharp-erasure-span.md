# Opposite prime selectors can disappear after two cuts

[An existing cap-ten switch](https://github.com/eliottcassidy2000/abstract-structures/commit/712df3b32854c4b77b6abbab12d7295b5407a7b3) gives opposite requirements mod 3 and 5 while preserving the cut-three state. The earliest such erasure with full exterior padding is **two cuts**. At two cuts the smallest padded span is **36**. At three cuts it is **34**. With shorter padding and just a common nonzero finite frontier required, the respective minima are **24** and **18**.

## Fully padded witness, at cut two

```
0,2,6,12,14,{18|22},24,32,36
```

Mod 3 permits only 18: the fixed labels occupy classes 0 and 2 and 22 adds class 1. Mod 5 permits only 22: the fixed labels occupy 0,1,2,4 and 18 adds 3. Both choices have entire second row `011001`. In particular this is not a terminal-apex coincidence. Zero-based first changed gap i with n top gaps is fully padded through cut d when i≥d and i+1+d≤n−1, i.e. even the extreme affected depth-d windows exist. The full window does not use the residue restrictions to force the equality of the integer rows.

## Why two cuts are necessary

The [midpoint test](https://github.com/eliottcassidy2000/abstract-structures/blob/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0/abstract-concepts/gilbreath-one-cut-midpoint-erasure-cube.md) gives four box types up to orientation. Two types have fixed raw offsets (0,4,12,16) or (0,8,24,32), and alternatives (6,10) or (14,18), respectively. In each type both alternatives are already covered by fixed labels mod 3. The other two types have fixed offsets (0,6,18,24) and alternatives (8,16) or (10,14), respectively. In each type both alternatives are already covered by fixed labels mod 5. Thus no one-cut box can have *opposite* selectors at 3 and 5, regardless of context. Note that the latter two types fail *common-phase* admission mod 3, but individually need not fail: their mod-3 phases may differ.

## Exhaustive span test

Enumerate compositions of half the span with each part in 1,…,5. Move an interior label by adding k to one part and subtracting k from the next, orienting k>0 to count each pair once. Require equal entire rows, and opposite admission bits at 3 and 5. This examines all shorter tapes, not just single-box templates. At the stated minima the oriented counts are 6 (span 24), 8 (span 36), 4 (span 18), and 4 (span 34). If a zero frontier is allowed, the unpadded three-cut minimum drops to 14. Neither setting can be an actual prime tuple here: that is the point of opposite residue selectors.

## Replay

```js
function census(H,d,padded,needNonzero){
 const a=[];let out=[];
 function diff(w){for(let t=0;t<d;t++)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));return w;}
 const offsets=w=>w.reduce((z,v)=>(z.push(z.at(-1)+2*v),z),[0]);
 const good=(P,p)=>new Set(P.map(x=>x%p)).size<p;
 function walk(left){
  if(left){for(let k=1;k<=Math.min(5,left);k++){a.push(k);walk(left-k);a.pop();}return;}
  let n=a.length;if(n<d+2)return; const row=diff(a).join(""), X=offsets(a);
  if(needNonzero&&/^0+$/.test(row))return;
  let p=good(X,3),q=good(X,5);if(p===q)return;
  for(let i=padded?d:0;i<n-(padded?d:0)-1;i++) for(let k=1;k<=4;k++){
    if(a[i]+k>5||a[i+1]-k<1)continue;const b=[...a];b[i]+=k;b[i+1]-=k;
    const Y=offsets(b);
    if(good(Y,3)===p||good(Y,5)===q||diff(b).join("")!==row)continue;
    out.push({X,Y,row,i});
  }
 }
 walk(H);return out;
}
const cases=[[2,false,true,12,6],[2,true,true,18,8],[3,false,false,7,2],
             [3,false,true,9,4],[3,true,true,17,4]];
for(const [d,pad,nz,cap,count] of cases){
 for(let h=1;h<=cap;h++){
  const r=census(h,d,pad,nz);
  if(r.length!==(h===cap?count:0))throw Error(JSON.stringify([d,pad,nz,h,r]));
 }
 console.log(d,pad,nz,census(cap,d,pad,nz)[0]);
}
```