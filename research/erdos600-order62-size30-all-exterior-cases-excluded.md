# Every size-30 improvement must be on one isolated Schläfli page

In the order-62 page-local host, assume the largest fiber is 30. If a graph beats 648, **all 62 vertices lie on one base triangle**, whose other two fiber sizes sum to 32. This advances the [size-31 closure](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md). It does not exclude the isolated size-30 pages or unrestricted Erdős #600.

The [five-page exterior charge](https://github.com/eliottcassidy2000/math/blob/41f88d25f41d6f6ecd659eb9e8de163cfb9fb21e/research/erdos600-order62-five-page-exterior-charge.md) gives 640 if no head-pair mass exceeds 27. Otherwise mark that pair together with the head. If its mass is m, the exterior contributes at most 5 floor((32−m)²/4), by unique projection, so only m=28,29,30,31 need be considered for an exterior. With the threshold and coverage screens, the only surviving exterior case is one vertex outside a (15,16,30) page. Its 42 residual records then have *at most 633* edges under the reference-shape read. The outside vertex has no allowable edges since the host is page-local and must cover each actual edge by a triangle.

## Exact exterior replay

1. Load the functions through `dual` from the [size-32 verifier](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md), and load the definitions through `F` from the [mandatory-coverage price verifier](https://github.com/eliottcassidy2000/math/blob/73e9e10e99dca8beed7c1bbf2449b044b3a0bc30/research/erdos600-order62-13-18-31-simultaneous-budget.md). Rename that latter `LP` to `LPold`.
2. Load the restarted `LP` with reference-reserved thresholds and shape helper from the size-31 closure, without its final `records48` driver. The extracted geometry is unchanged at c=30; the 8×8 matching bound continues to be valid for x≥145 on the same 15×16 smaller board.
3. Run the following exterior driver. It compares the old upper bounds against the reduced limit because that comparison has the exterior price added separately.

```js
const rows=[],final=[];
for(let m=28;m<32;m++)for(let a=1;a<=m/2;a++){
 const b=m-a,r=32-m,lim=648-5*Math.floor(r*r/4);
 if(local(a,b,30)<=lim)continue;
 records.length=0;anchored(a,b,30,lim);
 const K=records.filter(w=>{
  const [a,b,c,x,U,V,E,J]=w;
  return F.every(fn=>fn(w)>lim&&fn([b,a,c,x,V,U,E,J])>lim);
 });
 if(!K.length)continue;
 const Q=K.filter(w=>dual(w,lim)[0]>lim);
 const W=Q.filter(w=>LPold(w)[0]>lim);
 rows.push([a,b,r,K.length,Q.length,W.length]);
 if(!W.length)continue;
 if(a!==15||b!==16||r!==1)throw Error([a,b,r]);
 for(const w of W){
  const M=new Map(),base=dual(w,648,true);
  for(const S of refShapes(...w.slice(4,7)))for(const t of refinedTypes(w,base,S)){
   const k=t.slice(0,3).join(",");
   if(!M.has(k)||M.get(k)[3]>t[3])M.set(k,t);
  }
  final.push(LP(w,[...M.values()])[0]);
 }
}
if(JSON.stringify(rows)!=="[[14,16,2,2,0,0],[15,15,2,20,0,0],[13,18,1,621,0,0],[14,17,1,2002,20,0],[15,16,1,2955,100,42]]")throw Error(rows);
if(final.length!==42||Math.max(...final)!==633)throw Error(final);
console.log({rows,cap:Math.max(...final)});
```

The updated bound for each of the 42 remaining records, in replay order, is:
```
624,632,621,624,626,623,623,626,625,625,622,627,618,624,630,621,631,632,616,619,626,632,613,615,622,633,609,614,628,610,612,624,603,605,604,607,604,605,605,606,606,607
```
