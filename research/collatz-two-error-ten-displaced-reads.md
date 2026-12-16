# Displaced repeats cut the twenty-table two-error repair to ten reads

The [centered repair](https://github.com/eliottcassidy2000/math/blob/da2977df624b0c0750eeb60fbe0a8aa8bedfbb0b/research/collatz-physical-two-error-bank-sharp-centered-repair.md) needs eleven reads. If we allow displaced products, **ten are enough**, without moving any of the original fourteen reads or enlarging the square. Two of the fresh physical products distinguish the 129 twin together with the 84 twin, so the centered one-use obstruction disappears. Distinct products in the same quotient interval are distinct physical reads and may supply the same mask twice.

This does not yet assert ten is sharp against displaced reads: some displaced masks distinguish three twins, and they have to be considered before claiming a lower bound.

## Explicit certificate and exact global-window replay

The upper bound is verified on all 190 pairs by actual integer division. 
```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const extra=[[3444,0,"11211062577","11607921353"],[6192,0,"15138354594","15455759982"],[5428,0,"12554568169","16337144513"],[4956,0,"12554568169","14916523251"],[5248,0,"13928895929","14236893088"],[3224,0,"10531604239","11567475634"],[6768,0,"15967270943","16016504724"],[5888,0,"14884024592","14948083436"],[6708,0,"14608354267","17351213451"],[2392,0,"9234038203","9788307386"],[5828,0,"13791990179","15967270943"]];
const triangle=[[172,0,"2523059099","2575959997"],[212,0,"2575959997","3109817029"],[340,0,"3551553155","3617417947"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>U||P!==u*w)throw Error('factor');return P;});}
const PB=evalRows(base),PE=evalRows(extra),PT=evalRows(triangle);
if(new Set([...PB,...PE,...PT]).size!==28)throw Error('reuse');
const read=(P,m)=>Number(P/m&1n);
let D=Infinity;
for(let i=0;i<20;i++)for(let j=0;j<i;j++){D=Math.min(D,[...PB,...PE].reduce((d,P)=>d+(read(P,m[i])^read(P,m[j])),0));}
if(D!==5)throw Error('distance');
for(let i=0;i<10;i++)if(PB.reduce((d,P)=>d+(read(P,m[i])^read(P,m[i+10])),0)!==3)throw Error('base twins');

const add=[["136485285490908116540","10424440310","13092816634"],["136485285490908116541","10448588079","13062557779"],["142682291808878473932","10913646534","13073750498"],["142682291808878473940","10578459863","13488002380"],["184701017574628702535","11572287599","15960631465"],["184701017574628702537","12434757229","14853608653"],["192107195857081080984","12124684534","15844304676"],["192107195857081080989","11642953711","16499867699"],["125149298323889169999","10656175003","11744298333"],["125149298323889170000","10372742500","12065208244"]].map(([p,x,y])=>{
 p=BigInt(p);x=BigInt(x);y=BigInt(y);
 if(x<1n||x>y||y>U||x*y!==p||p>1927n*N+1000n)throw Error('fresh product');
 return p;
});
if(new Set([...PB,...add]).size!==24)throw Error('reuse');
const DD=P=>Math.min(...m.flatMap((x,i)=>m.slice(0,i).map(y=>P.reduce((d,p)=>d+Number((p/x^p/y)&1n),0))));
if(DD([...PB,...add])!==5)throw Error('distance five');
```
