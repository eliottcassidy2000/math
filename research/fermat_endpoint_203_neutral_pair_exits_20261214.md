# A locked 203-slot bank can still move by paired neutral exchanges

At the mixed endpoint with all nonconstant large-prime slots kept, begin at [Riemann's 203-slot witness](https://github.com/eliottcassidy2000/math/blob/253106795de6cdfd5a247edc230cae7db445b7d8/research/fermat_mixed_endpoint_203_small_slots_two_neutral_moves.md). There is no neutral single-slot swap and no two-out/one-in shrink. There are exactly **three** neutral two-out/two-in exchanges, preserving all marked slots. None goes immediately to 202 by two-out/one-in. The third unlocks one new single-slot move, 478→1576, after which there is still no two-out/one-in shrink. This is a local exchange census, not a global 202-slot exclusion.

| Remove | Add | Six new minima |
|---|---|---|
|706,636|1281,1837|71,79,73,66,79,70|
|2109,98|1281,1640|72,79,72,66,79,71|
|2355,706|1659,1970|72,79,71,67,79,71|

The exact exchange condition uses just two layers of named pairs. At old distance 79, double losses force both added columns to separate the pair, and single losses require at least one. At distance 80, only double losses matter. All adjacent minima are initially at least 66 and their requirement is 43, so two removals cannot violate any adjacent constraint. A two-column exchange is therefore a joint lift, not a composition of legal single exchanges. In tournament language, the two changes must be read together on the named pairs before either change is projected to a count.

## Replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

let K=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}

const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const M=rows(p,1260,1260),mand=new Set(A);
const width=M[0].length;

const sol=[[[920,681],[572]],[[812],[2346]],[[1802],[1261]],[[770,217],[2355]]];

function allMin(C){
 const stride=Math.ceil(C.length/32), P=new Uint32Array(1260*stride);
 for(let i=0;i<1260;i++)for(let j=0;j<C.length;j++){
  const k=C[j];P[i*stride+(j>>5)]|=((M[i][k>>5]>>>(k&31))&1)<<(j&31);
 }
 let D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let i=0;i<1260;i++)for(let j=i+1;j<1260;j++)if(i%4!==j%4){
   let d=0;for(let h=0;h<stride;h++)d+=pop(P[i*stride+h]^P[j*stride+h]);
   D[i%4][j%4]=D[j%4][i%4]=Math.min(D[i%4][j%4],d);
 }
 return [D[0][1],D[0][2],D[0][3],D[1][2],D[1][3],D[2][3]];
}
const record=[];
for(const [drop,add] of sol){
 if(drop.some(k=>!K.includes(k)||mand.has(k))||add.some(k=>K.includes(k)))throw Error("edits");
 K=K.filter(k=>!drop.includes(k)).concat(add).sort((a,b)=>a-b);
 const d=allMin(K);
 if(d.some((x,i)=>x<([1,4].includes(i)?79:43)))throw Error(d);
 record.push([K.length,d]);
}
if(K.length!==203||new Set(K).size!==203||A.some(k=>!K.includes(k)))throw Error("bank");

if(JSON.stringify(record)!=="[[204,[71,79,73,70,79,72]],[204,[72,79,73,69,79,72]],[204,[73,79,72,68,79,72]],[203,[72,79,72,66,79,71]]]")throw Error(record);

const ALL=(1n<<2521n)-1n;
const pack=a=>a.reduceRight((x,w)=>(x<<32n)+BigInt(w),0n)&ALL;
const Q=M.map(pack);
function scan(K, s=1){
 const sel=K.reduce((x,j)=>x|(1n<<BigInt(j)),0n),free=ALL^sel;
 const str=Math.ceil(K.length/32),T=new Uint32Array(1260*str);
 for(let i=0;i<1260;i++)for(let j=0;j<K.length;j++){const k=K[j];T[i*str+(j>>5)]|=(M[i][k>>5]>>>(k&31)&1)<<(j&31);}
 const R=[],P=[];
 for(let a=0;a<1260;a++)for(let b=a+2;b<1260;b+=4){let d=0;for(let j=0;j<str;j++)d+=pop(T[a*str+j]^T[b*str+j]);if(d===79)R.push(Q[a]^Q[b]);else if(d===80&&s)P.push(Q[a]^Q[b]);}
 const K0=K.filter(j=>!mand.has(j));const U=K0.map(x=>{let b=1n<<BigInt(x),m=0n;const L=[];for(let i=0;i<R.length;i++)if(R[i]&b){m|=1n<<BigInt(i);L.push(R[i]);}const T0=P.filter(r=>r&b);return {b,m,L,T0,x}});
 const D=[];const undom=[];
 for(let i=0;i<U.length;i++){
 const a=U[i]; let p=free;for(const r of a.L){p&=r;if(!p)break;}if(p)undom.push([a.x,p]);
 if(s)for(let j=0;j<i;j++){
 const b=U[j];if(a.m&b.m)continue;
 let q=p;for(const r of b.L){q&=r;if(!q)break;}if(!q)continue;
 for(const r of a.T0)if(r&b.b){q&=r;if(!q)break;}
 if(q){const z=(q&-q).toString(2).length-1;D.push([a.x,b.x,z]);}
 }
 }
 return {D,undom,near:R.length};
}
const swap=(K,a,b)=>K.filter(x=>!a.includes(x)).concat(b);
function list(N){const o=[];while(N){let t=N&-N;o.push(t.toString(2).length-1);N-=t}return o;}

function twins(K){
 const sel=K.reduce((x,j)=>x|(1n<<BigInt(j)),0n),free=ALL^sel;
 const str=Math.ceil(K.length/32),T=new Uint32Array(1260*str);
 for(let i=0;i<1260;i++)for(let j=0;j<K.length;j++){const k=K[j];T[i*str+(j>>5)]|=(M[i][k>>5]>>>(k&31)&1)<<(j&31);}
 const R=[],P=[];
 for(let a=0;a<1260;a++)for(let b=a+2;b<1260;b+=4){let d=0;for(let j=0;j<str;j++)d+=pop(T[a*str+j]^T[b*str+j]);if(d===79)R.push(Q[a]^Q[b]);else if(d===80)P.push(Q[a]^Q[b]);}
 const K0=K.filter(j=>!mand.has(j));const U=K0.map(x=>{let b=1n<<BigInt(x);return {b,x,L:R.filter(r=>r&b),L1:P.filter(r=>r&b)}});
 const D=[];
 for(let i=0;i<U.length;i++)for(let j=0;j<i;j++){
  const a=U[i],b=U[j];let f=free;
  const debt=[];
  for(const r of a.L)if(r&b.b){f&=r;if(!f)break;}else debt.push(r);
  if(!f)continue;
  for(const r of b.L)if(!(r&a.b))debt.push(r);
  for(const r of a.L1)if(r&b.b)debt.push(r);
  for(let z=f;z;){const c=z&-z;z-=c;let u=z;
   for(const r of debt)if(!(r&c)){u&=r;if(!u)break;}
   for(const d of list(u))D.push([a.x,b.x,c.toString(2).length-1,d]);
  }
 }
 return D;
}

if(scan(K).D.length||scan(K,0).undom.length)throw Error("single exit");
const D=twins(K);
if(JSON.stringify(D)!=="[[706,636,1281,1837],[2109,98,1281,1640],[2355,706,1659,1970]]")throw Error("pairs");
const got=[];
for(const [a,b,c,d] of D){
 const z=swap(K,[a,b],[c,d]),m=allMin(z),r=scan(z);
 if(m.some((v,i)=>v<([1,4].includes(i)?79:43))||r.D.length)throw Error("invalid exit");
 got.push(r.undom.flatMap(([x,J])=>list(J).map(y=>[x,y])));
}
if(JSON.stringify(got)!=="[[],[],[[478,1576]]]")throw Error("unlocked switches");
const w=swap(swap(K,[2355,706],[1659,1970]),[478],[1576]);
if(allMin(w).join()!=="72,79,71,68,79,71"||scan(w).D.length)throw Error("unlocked slot");
```
