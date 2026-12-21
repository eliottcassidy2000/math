# The fourth row creates an all-ones exception on the eight-phase fibre

The [three-row law](https://github.com/eliottcassidy2000/math/blob/f4bd0dcd898cfe79a65a053b3363cde02ef690ca/research/gilbreath-three-shallow-rows-all-lane-distance-law.md) has adjacent-pair witnesses. With four complete physical rows and period eight, sufficiently long lanes instead have distance captured by the **all-ones** difference, which vanishes on every later row.

For a base lane length L=7+8k+j, 0≤j≤7, the full four-row distance is exactly:
```
k=0: 4, 6, 8, 9, 10, 10, 10, 10
k=1: 14,16,17,18,19,20,20,20
k>=2: L.
```
In particular the actual fifteen-cell lane (j=0,k=1) of the [128-state prime witness](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) has full four-row distance 14, compared with 11 at three rows. This is the complete menu, not the minimum fixed or adaptive query budget.

Each nonzero even eight-bit difference x contributes an affine function of k: one additional period adds the sum of the four cyclic row weights. The all-ones word has slope 8, and every other nonzero word has slope at least 10, as checked by the 127-word replay. At k=2 the all-ones word already attains the minimum at every j; slope comparison proves the assertion at all later k. The finite prime lane already exists; longer lanes in this statement are model fibres, not claims about realized prime blocks.

```js
function wt(x){let s=0;for(;x;x&=x-1)s++;return s}
const want=[[4,6,8,9,10,10,10,10],[14,16,17,18,19,20,20,20],[23,24,25,26,27,28,29,30]];
const best=want.map(r=>r.map(()=>Infinity));
for(let x=1;x<256;x++)if(wt(x)%2===0){
 const rows=[x];
 for(let t=0;t<3;t++){let u=rows[t];rows.push(u^((u>>1)|((u&1)<<7)))}
 const slope=rows.reduce((a,b)=>a+wt(b),0);
 if(x===255?slope!==8:slope<10)throw Error("bad slope");
 for(let k=0;k<=2;k++)for(let j=0;j<8;j++){
  let s=0,L=7+8*k+j;
  for(let t=0;t<4;t++)for(let i=0;i<L-t;i++)s+=(rows[t]>>(i%8))&1;
  best[k][j]=Math.min(best[k][j],s);
 }
}
if(best.join()!==want.join())throw Error(best);
```
