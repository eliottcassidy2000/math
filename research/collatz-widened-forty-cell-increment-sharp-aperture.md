# Sharp aperture at 40 cells per distance-eight increment

**Proved on both widened rails.** At distance 8h with at most 40h physical products (h≥1 fixed), the sharp leading radius in units of sqrt(minimum order) is **sqrt(3024/121)**. The recent [40-cell bank](https://github.com/eliottcassidy2000/math/blob/d7d29a4b663f4019cee1c9282b6c16bc4b82c178/research/heraclitus_collatz_widened_aperture_three_extra_reads_20261216.md) reached sqrt(3276/121); this lowers the coefficient from about 5.203 to 4.999. The [37h-tight bank](https://github.com/eliottcassidy2000/math/blob/132c70528987cf5e41a36c9bd8f28bb0f4f835be/research/heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md) still has the higher sharp coefficient sqrt(336/11). These are absolute incidence codes, not hidden-table order decoders.

## Exact dual bound before the critical slope

Use numerator units 1/242 for product slopes. Immediately below 6048 the available nonzero masks are exactly those with first phase at most 5616; the [widened palette sweep](https://github.com/eliottcassidy2000/math/blob/a7837e931d99f55758b5f5b6f7929f757287c343/research/collatz-full-widened-palette-sharp-square-root-constants.md) identifies the same mask phases on both rails. Assign the following integer weights to input differences:
```
(1:4), (2:1), (4:3), (8:2), (16:1), (32:3), (36:1),
(64:1), (72:1), (128:5), (144:1), (256:2), (512:2),
(520:1), (522:1), (871:1), (879:1).
```
The sum is 31. Each available read separates weighted mass at most six (exact parity check below). Thus a distance-8h code below the critical slope needs at least 31·8h/6=124h/3>40h cells. Repeated masks do not evade this inequality.

At 6048 mask 208 enters. The following count vector has length 40 and distance eight:
```
[[3,4],[8,2],[32,2],[36,4],[72,2],[96,2],[128,4],[144,2],
 [208,2],[257,4],[260,4],[520,2],[530,4],[584,2]]
```
The first phase of every listed mask is ≤6048. Multiply its counts by h. The [simultaneous distinct-product lift after real merger widening](https://github.com/eliottcassidy2000/math/blob/f9cb60cc62dad2588e38e234662c10bf391ad491/research/collatz-widened-30-wrap-absolute-all-distances.md) and the rational-factor balancing in the palette sweep realize those counts in a common square arbitrarily near sqrt(6048/242) times sqrt(minimum order). The slope bound is on the limiting coefficient and does not assert zero additive error.

## Exact replay of phase and coding certificates

```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const F=new Map([[0,0]]), B=new Map(), p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 let s=j*T[i][0]*242/T[i][1];if(s>=31*242)continue;
 (B.get(s)??B.set(s,[]).get(s)).push([j,i]);
}
for(const [s,J] of [...B].sort((a,b)=>a[0]-b[0])){
 let m=0;
 for(const sign of [-1,1]){
  J.sort((a,b)=>sign*(a[0]-b[0]));
  for(let k=0;k<J.length;k++){
   m^=1<<J[k][1];
   if(J[k+1]?.[0]!==J[k][0]&&!F.has(m))F.set(m,s);
  }
 }
 if(m!==0)throw Error("phase does not close");
}
const W=[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]];
const X=[[3,4],[8,2],[32,2],[36,4],[72,2],[96,2],[128,4],[144,2],[208,2],[257,4],[260,4],[520,2],[530,4],[584,2]];
const sum=(z,f)=>z.reduce((s,t)=>s+f(t),0);
if(sum(W,([,n])=>n)!==31 || [...F].some(([m,s])=>s<6048&&sum(W,([v,n])=>n*p(m&v))>6))throw Error("dual");
if(sum(X,([,n])=>n)!==40||X.some(([m])=>F.get(m)>6048||!F.has(m))||F.get(208)!==6048)throw Error("phase");
for(let v=1;v<1024;v++)if(sum(X,([m,n])=>n*p(m&v))<8)throw Error("distance");
```
