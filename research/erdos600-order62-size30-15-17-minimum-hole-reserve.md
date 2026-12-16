# Minimum hole reserves close the isolated (15,17,30) Schläfli page

In the fixed order-62 page-local host the isolated **(15,17,30)** page cannot beat 648. Together with the [closed (14,18,30) page](https://github.com/eliottcassidy2000/math/blob/0e1d4306de2faa1b71a9786e689ea740b9d518d1/research/erdos600-order62-size30-14-18-minimum-hole-reserve.md), this leaves only **(16,16,30)** at largest fiber 30. Smaller largest fibers and arbitrary hosts are not covered.

There are 1,652 records after the low-hole lean bank, 111 after coupled complement capacity, and 85 after the full mixed-link pass. Every one then closes by adding physical reserves to the mixed-link pair lower bounds.

For each reference record, test whether a physical row/column with at most h holes could be fully covered. Each unsuccessful trial certifies an actual local reserve. If all rows require at least L holes and all columns M, two rectangles with r,s omitted rows and columns necessarily omit at least `max(Lr,Ms,Lr+Ms−rs)` holes. Charge that reserve to both the individual type lists and the paired reuse cuts. There is no inference from a histogram to a hypothetical labeled layout; every physical layout obeys the same reserve.

The [standalone 14-by-18 replay](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) provides the same definitions. For this page, remove its driver starting at `anchored(14,18,30,648);` and substitute:
```js
anchored(15,17,30,648);
const accepted=records.filter(w=>{const [a,b,c,x,U,V,E,J]=w;return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);});
const lead=accepted.filter(w=>LPleanPlain(w)[0]>648);
const second=lead.filter(w=>LPlean(w)[0]>648);
const last=second.filter(w=>LP(w)[0]>648);
if(String([lead.length,second.length,last.length])!=="1652,111,85")throw Error("census");
let max=0;
for(const w of last){
 const types=dual(w,648,true),q=deriveMin(w,types);
 if(!q)continue;
 const [mins]=q, T=minType(w,types,mins);
 if(!T.length)continue;
 const v=LP(w,T,-1,-1,mins)[0];
 if(v>648)throw Error(JSON.stringify([w,mins,v]));
 max=Math.max(max,v);
}
console.log({remaining:0,max});
```
Floating pivots suggest nonnegative prices. The integer residual inequality checks those prices on every type before the cap is used.
