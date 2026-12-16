# Nine additional products are optimal for two-error correction in the full square

The [eleven-addition sharp result for fresh centers](https://github.com/eliottcassidy2000/math/blob/da2977df624b0c0750eeb60fbe0a8aa8bedfbb0b/research/collatz-physical-two-error-bank-sharp-centered-repair.md) does not apply when new queries may reuse a phase with a displaced product. For the same twenty tables, square, and original fourteen physical products, the optimum with **arbitrary fresh products in the square is nine**. In fact all new queries have phases at most 7611. The appended nine factor pairs below produce a code of length 23 and distance five.

### Exact lower bound without factoring

Write the two moduli of a named twin as b and c=b+12. For a product P, twin disagreement occurs precisely in the threshold windows [k b,k c), with positive integer k. This description holds throughout the square since the thresholds interlace there: k c < (k+1)b for every k b≤U². Inside the window the two floors differ by one; outside all windows they are equal.

Drop just the twin indexed 5, whose base divisor is 144. The complete endpoint sweep below proves that an arbitrary integer product P≤U² intersects at most **two of the nine retained twin windows**. Each retained twin begins at Hamming distance three, needing two more reads. Hence at least 18/2=9 extra products. This counts even products that cannot be factored in the square. On the other hand the two new triple hits at phases 4032 and 7488 both include the dropped twin, explaining why centered stock does not give the correct bound in the displaced model. Another new double hit is at phase 7611, outside the grid of integer y/4. The construction reuses quotient words when useful, but never reuses a physical product.

The [CRT matched-cut distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) is literal here: many products have the same reading word, but the sole-read constraint is on which product has been used. This is a sharp finite correction theorem, not a Collatz descent result.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const extra=[[5704,-10,"13780706386","15640337776"],[3612,-6,"8975216301","15206907657"],[4888,-6,"11987888216","15407302291"],[7488,-12,"16647334450","16996489170"],[4032,1,"10098060503","15087616823"],[5084,0,"13791990179","13928895929"],[7611,-3,"16052313269","17916046716"],[7544,5,"16703129109","17066400479"],[5546,0,"13711404584","15283964149"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PB=products(base),PE=products(extra);
if(new Set([...PB,...PE]).size!==23)throw Error('repeat');
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);
let d=20;for(let i=0;i<20;i++)for(let j=0;j<i;j++)d=Math.min(d,dist([...PB,...PE],i,j));
if(d!==5||Array.from({length:10},(_,i)=>dist(PB,i,i+10)).some(x=>x!==3))throw Error('distance');
const ev=new Map();const inc=(x,d)=>ev.set(x,(ev.get(x)??0)+d);
let stock=0;
for(let i=0;i<10;i++)if(i!==5){
 const b=m[i],c=m[i+10];
 for(let k=1n;k*b<=R;k++){
  if(k*c>=(k+1n)*b)throw Error('threshold interlacing');
  inc(k*b,1);inc(k*c,-1);stock++;
 }
}
let n=0,cap=0;
for(const [x,t] of [...ev].sort(([x],[y])=>x<y?-1:x>y?1:0)){
 if(x>R)break;n+=t;cap=Math.max(cap,n);
}
if(cap!==2)throw Error('global coverage');

```