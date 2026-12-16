# Eight further reads with the original all-table XOR reserve pinned

Pin phases 1516, 1472, 2944 with their [original physical products](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md), in addition to the fourteen base products. In the same square, the exact number of further products for distance five is **eight**, giving 25 total reads. This complements the [23-read optimum without a pin](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md).

The two nonzero-price reserve reads each distinguish twins 184 and 64, and distinguish no other twin. Those two twins already reach distance five; the remaining eight twins each need two distinctions. The complete threshold sweep for these eight has overlap at most two. Thus 16 units of deficit require at least eight fresh products, even without imposing factorability. The eight products below attain the bound on all 190 pairs, and use two distinct products in the phase-7611 window, not one product twice. No phase above 7708 is used.

Thus the reserve costs two queries overall in the unrestricted model, not three: the pinned reserve does some of the same work as the reliability bank. This is specific to the named reserve; choosing a different reserve is a different optimization problem.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const extra=[[7488,26,"16599917161","17045039258"],[7611,-3,"16052313269","17916046716"],[5828,2,"14174519553","15536360383"],[6888,0,"16018491489","16248363058"],[3444,-3,"10242354261","12705783198"],[4888,0,"13510767721","13670653022"],[7611,9,"16907287854","17010060804"],[4464,0,"12898006134","13077950754"]];
const pinned=[[1516,0,"3197135227","17917453517"],[1472,0,"7442012296","7474041718"],[2944,0,"10303839988","10796345912"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PP=products(pinned),PB=[...products(base),...PP],PE=products(extra);
const Q=new Set();for(const z of m){const [b,x,y]=PP.map(p=>Number(p/z&1n));if(b!==(x^y))throw Error('reserve');Q.add(2*x+y);}if(Q.size!==4)throw Error('reserve rank');
if(new Set([...PB,...PE]).size!==25)throw Error('repeat');
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);
let d=20;for(let i=0;i<20;i++)for(let j=0;j<i;j++)d=Math.min(d,dist([...PB,...PE],i,j));
if(d!==5||Array.from({length:10},(_,i)=>dist(PB,i,i+10)).some((x,i)=>x!==([1,9].includes(i)?5:3)))throw Error('distance');
const ev=new Map();const inc=(x,d)=>ev.set(x,(ev.get(x)??0)+d);
let stock=0;
for(let i=0;i<10;i++)if(i!==1&&i!==9){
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