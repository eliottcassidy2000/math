# The size-31 Schläfli case reduces to three isolated pages

After the [size-32 exclusion](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md), assume the largest fiber has size 31. A page-local competitor above 648 edges must be supported on a single base triangle; the only surviving size profiles are **(13,18,31), (14,17,31), and (15,16,31)**. None of these pages is asserted attainable or excluded here.

The five-pair knapsack gives 641 if every head pair has mass at most 25. A pair of mass m≥26 leaves r=31−m exterior vertices, hence any putative competitor needs more than 648−5 floor(r²/4) on the marked page by the unique-projection accounting. For r≥1, the relaxed local bound and the all-width one-axis reference budgets leave only two profiles: (14,16,31) with 92 records and (15,15,31) with 194, both r=1. The simultaneous joint-overlap test closes every one. For r=0, the surviving single-axis record counts are 2006,3506,4352 for the three indicated pages. The order-62 finite host is not the original asymptotic problem.

## Replay

Use all definitions from the size-32 exclusion above (stop before `const T=oneThreshold.toString();`). Append:

```js
if(cap(31,25)!==641)throw Error("small groups");
const T=oneThreshold.toString();
const F=Array.from({length:7},(_,i)=>{
 let t=i+2;
 return Function("upperHull","return "+T.replace("h<3","h<"+(t-2))
 .replace("h===3","h==="+(t-2)).replace("u>=5","u>="+t))(upperHull);
});
const outside=[],inside=[];
for(let m=26;m<=31;m++)for(let a=1;a<=m/2;a++){
 const b=m-a,r=31-m,lim=648-5*Math.floor(r*r/4);
 if(local(a,b,31)<=lim)continue;
 records.length=0;anchored(a,b,31,lim);
 const K=records.filter(w=>{
   const [a,b,c,x,U,V,E,J]=w;
   return F.every(fn=>fn(w)>lim&&fn([b,a,c,x,V,U,E,J])>lim);
 });
 if(!K.length)continue;
 if(r===0){inside.push([a,b,K.length]);continue;}
 outside.push([a,b,r,K.length]);
 if(K.some(w=>dual(w,lim)[0]>lim))throw Error(JSON.stringify([a,b,r]));
}
if(JSON.stringify(outside)!=="[[14,16,1,92],[15,15,1,194]]")throw Error(JSON.stringify(outside));
if(JSON.stringify(inside)!=="[[13,18,2006],[14,17,3506],[15,16,4352]]")throw Error(JSON.stringify(inside));
output({outside,inside});
```
