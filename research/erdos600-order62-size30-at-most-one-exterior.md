# No size-30 Schläfli competitor has two exterior vertices

Continue [the strict size-31 cap](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md). If a page-local order-62 lift with largest fiber 30 exceeds 648 edges, then at least **61 vertices lie on one base triangle**. The isolated (11,21,30) page is also excluded above 648.

The [five-page exterior charge](https://github.com/eliottcassidy2000/math/blob/41f88d25f41d6f6ecd659eb9e8de163cfb9fb21e/research/erdos600-order62-five-page-exterior-charge.md) gives 640 when the largest head pair has mass ≤27. A larger pair has exterior mass r≤4 and the marked page must exceed 648−5 floor(r²/4). For r≥2, the all-width single-axis charge leaves only (14,16,30) and (15,15,30), each with two exterior vertices. Their 2 and 20 surviving references respectively are all excluded by the joint overlap charge at budget 643. The (11,21,30) page has just one single-axis record and the joint charge gives 630 on that record. These screens do not exclude all isolated or one-exterior pages.

## Exact replay

Run the first code block of the five-page exterior note to check its 640 bound. Then use the first block of the [size-32 mandatory-coverage proof](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md) up to the declaration of `survivors` (exclusive), so it defines both `dual` and `F`. Append:
```js
const T30=[];
for(let m=28;m<=30;m++)for(let a=1;a<=m/2;a++){
 let b=m-a,r=32-m,lim=648-5*Math.floor(r*r/4);
 if(local(a,b,30)<=lim)continue;
 records.length=0;anchored(a,b,30,lim);
 const K=records.filter(w=>{
  const [a,b,c,x,U,V,E,J]=w;
  return F.every(f=>f(w)>lim&&f([b,a,c,x,V,U,E,J])>lim);
 });
 if(K.length){
  if(K.some(w=>dual(w,lim)[0]>lim))throw Error(JSON.stringify([a,b,r]));
  T30.push([a,b,r,K.length]);
 }
}
if(JSON.stringify(T30)!=="[[14,16,2,2],[15,15,2,20]]")throw Error(JSON.stringify(T30));
records.length=0;anchored(11,21,30,648);
const V30=records.filter(w=>{
 const [a,b,c,x,U,V,E,J]=w;
 return F.every(f=>f(w)>648&&f([b,a,c,x,V,U,E,J])>648);
});
if(JSON.stringify(V30)!=="[[11,21,30,144,8,11,11,77]]"||dual(V30[0])[0]!==630)throw Error("isolated rectangle");
```
This proves a reduction in a page-local host, not Erdős #600 in unrestricted graphs.
