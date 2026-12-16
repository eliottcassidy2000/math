# Size 32 reduces to three isolated pages in the order-62 Schläfli host

Continue the [strict size-33 screen](https://github.com/eliottcassidy2000/math/blob/8dbe1dbbd8bd443f76651bbf2c61c9f5b6acf214/research/erdos600-order62-14-15-33-reference-column-budget.md). For a largest fiber of **32**, a page-local lift exceeding 648 edges must be supported on exactly one base triangle, with fiber sizes **(13,17,32), (14,16,32), or (15,15,32)**. In particular no depleted size-32 profile can improve 648 by spreading mass over other pages. The three isolated cases are not excluded.

With every head pair of mass at most 26, the five-pair calculation caps the host at 644. A marked head pair of mass at least 27 leaves only r≤3 exterior vertices. The [unique-projection charge](https://github.com/eliottcassidy2000/math/blob/6f37971f867fc60b9483fb95986272a1e45b23dc/research/erdos600-order62-shared-hole-reference-excludes-size34.md) leaves an interior requirement exceeding 648−5 floor(r²/4). With r>0 the one-threshold reference histogram eliminates every case. With r=0 the only survivors have the three sizes above.

On the isolated cases, expand the size-33 hole charge to row thresholds t=2,…,8 and check both orientations of the board. A used column with h holes cannot occur when h<t−2; at h=t−2 it costs two incident edges; at larger h it costs at least one. The original proof for t=5 therefore applies verbatim. Under this test the remaining reference-record counts and bounds are:

| Board | Before new charge | After all widths and transposes | Largest upper bound |
|---|---:|---:|---:|
| 13×17 | 806 | 139 | 662 |
| 14×16 | 1492 | 700 | 678 |
| 15×15 | 1760 | 976 | 679 |

These are counts of relaxed reference records, not counts of graphs or claims of attainability.

## Exact replay

Use the first JavaScript block of the pinned size-33 screen, deleting its test line `anchored(14,15,33,648);` and everything from `const bounds=records.map(oneThreshold);` down. Append:
```js
if(cap(32,26)!==644)throw Error("pair cap");
const keep=[];
for(let m=27;m<=30;m++)for(let a=1;a<=m/2;a++){
 const b=m-a,r=30-m,lim=648-5*Math.floor(r*r/4);
 if(local(a,b,32)<=lim)continue;
 records.length=0;anchored(a,b,32,lim);
 if(records.some(w=>oneThreshold(w)>lim))keep.push([a,b,r,records.length]);
}
if(JSON.stringify(keep)!=="[[13,17,0,806],[14,16,0,1492],[15,15,0,1760]]")throw Error(JSON.stringify(keep));
const T=oneThreshold.toString();
const F=Array.from({length:7},(_,i)=>{
 let t=i+2;
 return Function("upperHull","return "+T.replace("h<3","h<"+(t-2))
 .replace("h===3","h==="+(t-2)).replace("u>=5","u>="+t))(upperHull);
});
const stats=[];
for(const [a,b] of keep){
 records.length=0;anchored(a,b,32,648);
 const bounds=records.map(w=>{
   const [a,b,c,x,U,V,E,J]=w;
   return Math.min(...F.flatMap(fn=>[fn(w),fn([b,a,c,x,V,U,E,J])]));
 });
 stats.push([a,b,bounds.length,bounds.filter(z=>z>648).length,Math.max(...bounds)]);
}
if(JSON.stringify(stats)!=="[[13,17,806,139,662],[14,16,1492,700,678],[15,15,1760,976,679]]")throw Error(JSON.stringify(stats));
```
This is a page-local result for the fixed host of [Erdős #600](https://www.erdosproblems.com/600), not an exclusion in an arbitrary graph or a solution of the general problem.
