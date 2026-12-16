# All largest-fiber-30 pages close in the fixed order-62 Schläfli host

**The fixed page-local host cannot exceed 648 if its largest fiber is 30.** This completes just that largest-fiber stratum. The earlier size-31 and size-32 results also stay in force. It does not settle smaller fibers or the original unrestricted Erdős problem.

The [exterior screen](https://github.com/eliottcassidy2000/math/blob/12417818fd01ea503135ca846c67e99933af2057/research/erdos600-order62-size30-all-exterior-cases-excluded.md) forces the page to be isolated. The [skew-page sieve](https://github.com/eliottcassidy2000/math/blob/4c648c58676dce95a26631678010df77433d1616/research/erdos600-order62-size30-only-three-balanced-pages.md) reduces to exactly three boards. The first two were closed in the [14×18 calculation](https://github.com/eliottcassidy2000/math/blob/0e1d4306de2faa1b71a9786e689ea740b9d518d1/research/erdos600-order62-size30-14-18-minimum-hole-reserve.md) and [15×17 calculation](https://github.com/eliottcassidy2000/math/blob/d5b4163f51afd1708fdeb916a4046e4be092b13e/research/erdos600-order62-size30-15-17-minimum-hole-reserve.md).

The final **16×16** board has:
- 2,043 reference records after the lean one-axis bank;
- 287 after the complement bank;
- 254 after the mixed-link and histogram bank;
- **zero** after reserving the mandatory holes across the rectangles.

The largest conditional cap in the final pass is **620**. For comparison the analogous caps are 548 on 14×18 and 608 on 15×17. These are bounds **after assuming an above-648 competitor and deriving row/column reserves**, not universal unconditional page caps. Reserve inference need not find the maximal row/column minima: each integer price certificate rules out one possible low-hole strip, and the resulting certified lower floors already suffice.

## Replay

Use the [definitions of the earlier standalone replay](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js). Keep its definitions through the generated threshold bank `F`, and replace its driver starting with `anchored(14,18,30,648);` with:

```js
anchored(16,16,30,648);
const accepted=records.filter(w=>{
 const [a,b,c,x,U,V,E,J]=w;
 return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
});
const lead=accepted.filter(w=>LPleanPlain(w)[0]>648);
const second=lead.filter(w=>LPlean(w)[0]>648);
const last=second.filter(w=>LP(w)[0]>648);
if(String([lead.length,second.length,last.length])!=="2043,287,254")throw Error("census");
let max=0;
for(const w of last){
 const types=dual(w,648,true), q=deriveMin(w,types);
 if(!q)continue;
 const [mins]=q, T=minType(w,types,mins);
 if(!T.length)continue;
 const v=LP(w,T,-1,-1,mins)[0];
 if(v>648)throw Error(JSON.stringify([w,mins,v]));
 max=Math.max(max,v);
}
console.log({remaining:0,max});
```

The final charge `max(Lr,Ms,Lr+Ms−rs)` is paid by real holes in the omitted rows or columns. It is not an estimated number of incidences: the sole possible double count lies in the omitted (r\times s) rectangle. Simplex pivots are only a way to choose prices; the evaluation uses checked integer price inequalities. One can strengthen the local pair screen with the independent [exact two-link flow](https://github.com/eliottcassidy2000/math/blob/607feff98ab61e9542f08d4437f2ce682541cedf/research/erdos600-schlafli-exact-two-link-reuse-flow.md), but it is not required for this closure.
