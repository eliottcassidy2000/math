# Eight more products are sharp with the repaired XOR reserve pinned

Keep the fourteen base products and specifically the [repaired reserve at phases 1472, 2944, 1516](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md). Then **exactly eight** additional products are needed for distance five in the original square: **25 total**, including the three reserve products. The [unconstrained optimum of 23](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md) does not require this reserve.

Phases 1472 and 2944 already supply both needed distinctions for twin 184 and twin 64; phase 1516 closes the XOR. Each of the other eight twins still needs two distinctions. Sweep every multiple of either modulus of any of those eight twins, plus the first positive product. The quotient words are constant between consecutive boundaries, and the sweep verifies that at most two of the eight can be distinguished by any product anywhere in the square, even without requiring factorability. This forces eight fresh products. The witness realizes an eight-cycle on those twin marks, checks distinct factorizations, keeps the reserve intact, and reaches distance five on all 190 state pairs. This is an exact statement for this pinned reserve, not for an optimally chosen triangle.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>U||P!==u*w)throw Error('factor');return P;});}

const fixed=[[1472,0,"7442012296","7474041718"],[2944,0,"10303839988","10796345912"],[1516,0,"3197135227","17917453517"]];
const extra=[[6192,0,"15138354594","15455759982"],[3612,-1,"9594502042","14225364161"],[4956,0,"12554568169","14916523251"],[7316,-13,"16167807409","17098604244"],[5084,0,"13791990179","13928895929"],[4264,0,"8992470058","17917453517"],[6768,0,"15967270943","16016504724"],[4888,-6,"11987888216","15407302291"]];
const F=evalRows([...base,...fixed]), P=evalRows([...base,...fixed,...extra]), Q=evalRows(fixed);
const W=(p,j)=>Number((p/m[j])&1n);
const dist=(P,i,j)=>P.reduce((s,p)=>s+(W(p,i)^W(p,j)),0);
if(new Set(P).size!==25)throw Error('reuse');
const patterns=new Set();
for(let i=0;i<20;i++){
 const [a,b,c]=Q.map(p=>W(p,i));if((a^b)!==c)throw Error('reserve');
 patterns.add(2*a+b);
 for(let j=0;j<i;j++)if(dist(P,i,j)<5)throw Error('distance');
}
if(patterns.size!==4)throw Error('rank');
const live=[0,2,3,4,5,6,7,8], R=U*U, E=new Set([1n]);
for(const j of live){
 if(dist(F,j,j+10)!==3)throw Error('deficit');
 for(const d of [m[j],m[j+10]])for(let k=d;k<=R;k+=d)E.add(k);
}
for(const p of E)if(live.filter(i=>W(p,i)!==W(p,i+10)).length>2)throw Error('capacity');

```
