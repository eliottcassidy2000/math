# Sharp 33-cell absolute recovery on the 30-wrap board with three bad replies

For the ten orders in [the movable two-fault optimum](./heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md), **33 distinct physical products are necessary and sufficient to correct three errors** in the ten-bit parity-incidence code. This drops the pinned bank entirely. The displayed witnesses fit a shared square of radius **22,389**, and each queried product stays below the 31st root wrap. The whole radius square need not lie below that wrap.

## Lower and upper certificates

For three errors every nonzero input difference must have answer distance at least seven. The previous integral dual gives weight 37 to 18 named differences and charges any available mask at most eight, counted with multiplicity. Hence 8n≥259 and n≥33, even with arbitrary repeats of a mask. The replay includes the exact full-mask sweep and the dual inequalities, not a floating-point solver bound.

The factor pairs below give 33 different products on the fixed board. They yield minimum distance seven across all 1,023 nonzero differences; 18 attain seven. This supplies the matching upper bound. All ten absolute bits are recovered by nearest codeword decoding under at most three wrong replies. The labels are arbitrary incidence input bits, **not** 1,024 admissible choices for one Collatz orbit or one hidden table. In particular this keeps the exact board, including its exceptional order phase; it does not assert the same radius for a repaired uniform-phase board.

## An exact distance increment in the mask model

For unrestricted mask multiplicities (not preassigned distinct physical products), the 74-row multiset in the replay attains distance sixteen. The dual is exact there: 8·74=37·16. Concatenating this increment k times with the length-24 distance-five bank or with the new length-33 distance-seven bank gives the exact minimum **24+74k** at distance 5+16k and **33+74k** at distance 7+16k. The same dual gives equality in both arithmetic progressions. This is an exact periodic increment for two residues in the relaxed integer problem, not a claim of physical availability for arbitrarily many copies on this fixed board.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512];
const weight=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const cells=[[1,4173,3661],[3,18035,17789],[5,20497,19379],[5,20515,19362],[5,20629,19255],[9,20396,20224],[9,20477,20144],[2,7138,4086],[10,16481,15927],[530,19615,17843],[386,21721,21484],[386,22297,20929],[386,22389,20843],[36,14938,14504],[36,15112,14337],[36,15131,14319],[260,16997,16996],[520,12592,11912],[72,17480,17162],[584,17791,16862],[584,18565,16159],[584,18618,16113],[144,11336,11227],[208,19602,19478],[208,19748,19334],[48,20434,20242],[48,20510,20167],[48,20641,20039],[96,18949,18710],[128,9137,4643],[256,4854,4578],[768,14182,14102],[768,14268,14017]];
const period=[[1,3],[3,5],[5,5],[9,3],[2,1],[10,2],[530,1],[386,7],[36,8],[260,3],[8,1],[520,2],[72,2],[584,6],[144,3],[80,1],[208,5],[48,6],[96,2],[128,1],[768,6],[512,1]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const at=P=>M.reduce((s,z,i)=>s|((((P%z)^(P%(z+12)))&1)<<i),0);
const seen=new Set();
for(const m of M)for(let j=1;j<=30;j++)
 for(let p=j*m;p<j*(m+12)&&p<31*M[0];p++)seen.add(at(p));
if(seen.size!==30||A.some(x=>!seen.has(x))||
   weight.reduce((a,[v,w])=>a+w,0)!==37||
   A.some(a=>weight.reduce((s,[v,w])=>s+w*par(v&a),0)>8))throw Error("dual");
const pp=new Set();
for(const [a,x,y] of cells){
 const p=x*y;if(pp.has(p)||p>=31*M[0]||at(p)!==a||
 Math.max(x,y)>22389||Math.max(x,y)>=M[0])throw Error("cell");
 pp.add(p);
}
let dist=1023, count=0, d16=1023;
for(let v=1;v<1024;v++){
 const d=cells.reduce((s,[a])=>s+par(a&v),0);
 dist=Math.min(dist,d);count+=+(d===7);
 d16=Math.min(d16,period.reduce((s,[a,c])=>s+c*par(a&v),0));
}
if(cells.length!==33||dist!==7||count!==18||period.some(([a])=>!seen.has(a))
 ||period.reduce((s,[a,c])=>s+c,0)!==74||d16!==16)throw Error("distance");
```

The [literal CRT lift](./collatz-literal-strip-bank-crt-product-lift.md) makes a separate distinction: a finite multiplicity list can sometimes be realized on changing orders by choosing shared progression parameters, but that does not automatically preserve a fixed board's wrap profile or produce distinct products of a mask with no remaining strip slots. The 33-cell claim here needs no such lift.
