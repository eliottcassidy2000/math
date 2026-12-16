# No XOR reserve can be free in an optimal 23-read Collatz bank

On the [full-square 23-read optimum](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md) with the original fourteen products pinned, one cannot assemble a reserve triangle from any three of the 23 reads. Here “triangle” means three distinct reads giving x,y,x XOR y in some order on all twenty tables, with all four possible pairs realized. It may use original reads or new reads in any mixture. This is an impossibility even before factoring the new products.

Drop twin 144, as in the sharp distance-five lower bound. The other nine twins need eighteen additional hits, and each product can hit at most two of them. A bank with exactly nine new products therefore uses only words hitting exactly two of these nine twins. To test a free triangle it is enough to take the union of the original words and every such saturated word in the whole integer product range up to the side squared. This is not a sample: sweep all multiples of each of the twenty moduli, changing the respective bit at each threshold, and group simultaneous arrivals before recording a word. The union has no XOR triple at all. In particular the minimum joint budget is at least 24; [a pinned triangle fits in 25](https://github.com/eliottcassidy2000/math/blob/e1896dc349c8a502a97ed13af997d143b4970003/research/collatz-physical-pinned-xor-exact-eight-more.md). This does not decide the 24-read case.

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
const word=p=>m.reduce((z,d,j)=>z|(Number(p/d&1n)<<j),0);
const ev=[];for(let i=0;i<20;i++)for(let h=1n;h*m[i]<=R;h++)ev.push([h*m[i],i]);ev.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
const C=new Map();let w=0;for(let e=0;e<ev.length;){let [l]=ev[e],j=e;for(;j<ev.length&&ev[j][0]===l;j++)w^=1<<ev[j][1];if(!C.has(w))C.set(w,[]);C.get(w).push([l,j<ev.length?ev[j][0]-1n:R]);e=j;}
const twin=w=>((w^(w>>10))&1023)&~(1<<5);
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
const allowed=[...C.keys()].filter(w=>pop(twin(w))===2), B=PB.map(word),W=[...new Set([...B,...allowed])],S=new Set(W);let tri=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){let x=W[i]^W[j];if(!S.has(x)||x>=W[i]||x>=W[j])continue;let rank=new Set(m.map((_,h)=>2*(W[i]>>h&1)+(W[j]>>h&1)));if(rank.size!==4)continue;tri.push([W[i],W[j],x]);}

if(allowed.length!==69||tri.length)throw Error('free reserve');
if([...C.keys()].some(w=>pop(twin(w))>2))throw Error('weighted cut');
for(let i=0;i<10;i++)if(i!==5&&dist(PB,i,i+10)!==3)throw Error('twin deficit');
```
