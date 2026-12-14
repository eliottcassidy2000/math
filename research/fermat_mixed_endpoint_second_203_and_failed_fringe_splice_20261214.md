# A second 203-slot mixed Fermat bank and a failed common-core splice

At the mixed quotient ceiling of 68,400 wrong replies, keeping all nonconstant large-prime slots, a second small bank of **203 slots** keeps all twenty-one marked slots. The total is 274,379, independently matching the [two-neutral-move construction](https://github.com/eliottcassidy2000/math/blob/253106795de6cdfd5a247edc230cae7db445b7d8/research/fermat_mixed_endpoint_203_small_slots_two_neutral_moves.md). Both use the [CRT handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md) with small distance at least 79 on opposite residues and at least 43 on adjacent residues.

Start at the published 205-slot list. Drop 2103 and 398 and add 779. Take three neutral moves 1410→823, 199→2365, 894→1841. Finally remove 1803 and 1395 and add 242, which gives 203. Every bank in the path is verified on all six rectangles. This uses a different 204 seed from the earlier 203 (the repair adding 779, rather than the one adding 572), and does not claim the shortest path from that seed.

## Crossing the two routes does not immediately give 202

The two 203 banks share **192** small slots. Their fringes have 11 each, so keeping the common core and drawing from their union would require selecting 10 from 22. For each opposite-residue pair, measure the core's separation deficit and retain the bit mask of fringe slots that pay it. Exactly 1,001 named pairs have positive deficit. On each branch the selected and still-available eligible slots bound the final possible separations. The replay rejects every 202-slot splice retaining that core, without even needing the adjacent rectangles. This is an obstruction to these fringes only, not a lower bound on the full physical bank or on all banks from the union.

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
const cap=79;
const width=M[0].length;
function find(K,maxSlack=2){
 const words=new Uint32Array(width);for(const k of K)words[k>>5]|=1<<(k&31);
 const stride=Math.ceil(K.length/32), packed=new Uint32Array(1260*stride);
 for(let a=0;a<1260;a++)for(let j=0;j<K.length;j++){const k=K[j];if(M[a][k>>5]>>>(k&31)&1)packed[a*stride+(j>>5)]|=1<<(j&31);}
 const near=[];
 for(let a=0;a<1260;a++)for(let b=a+2;b<1260;b+=4){
  let d=0;for(let w=0;w<stride;w++)d+=pop(packed[a*stride+w]^packed[b*stride+w]);
  if(d<=cap+maxSlack){const z=new Uint32Array(width);for(let w=0;w<width;w++)z[w]=M[a][w]^M[b][w];near.push({a,b,d,z});}
 }
 return {near,words};
}
const take=(r,k)=>r.z[k>>5]>>>(k&31)&1;


const U=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1407,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513,779,823,2365,1841,242];
const V=K.filter(k=>![920,681,812,1802,770,217].includes(k)).concat(572,2346,1261,2355);
const i=U.filter(k=>V.includes(k)), extra=[...U.filter(k=>!i.includes(k)),...V.filter(k=>!i.includes(k))], need=202-i.length;
const W=new Uint32Array(width);for(const k of i)W[k>>5]|=1<<(k&31);const close=[];
for(let a=0;a<1260;a++)for(let b=a+2;b<1260;b+=4){let d=0,z=0;for(let w=0;w<width;w++)d+=pop((M[a][w]^M[b][w])&W[w]);
if(d<cap){for(let k=0;k<extra.length;k++)if((M[a][extra[k]>>5]^M[b][extra[k]>>5])>>>(extra[k]&31)&1)z|=1<<k;close.push([z,cap-d]);}}
const guard=close.filter(([z,d],j)=>close.findIndex(([z2,d2])=>z===z2&&d===d2)===j);guard.sort((a,b)=>b[1]-a[1]);let tried=0,branches=0;
function go(j,t,n){branches++;if(!n){tried++;if(guard.every(([z,d])=>pop(t&z)>=d))return t;return null;}if(extra.length-j<n)return null;
 const tail=((1<<extra.length)-1)^((1<<j)-1);if(guard.some(([z,d])=>pop(t&z)+Math.min(n,pop(tail&z))<d))return null;
 return go(j+1,t|(1<<j),n-1)??go(j+1,t,n);}
const t=go(0,0,need);
if(i.length!==192||extra.length!==22||need!==10||guard.length!==1001||t!==null)throw Error("splice");
const moves=[[2103,398,779],[1410,823],[199,2365],[894,1841],[1803,1395,242]];
let bank=K.slice();const D=[];
for(const L of moves){const out=L.slice(0,-1),into=L.at(-1);if(out.some(k=>!bank.includes(k)||mand.has(k))||bank.includes(into))throw Error("bad move");
bank=bank.filter(k=>!out.includes(k)).concat(into);
const Q=Array.from({length:1260},()=>new Uint32Array(Math.ceil(bank.length/32)));
for(let a=0;a<1260;a++)for(let j=0;j<bank.length;j++)if(M[a][bank[j]>>5]>>>(bank[j]&31)&1)Q[a][j>>5]|=1<<(j&31);
const minima=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<1260;a++)for(let b=a+1;b<1260;b++)if(a%4!==b%4){
let d=0;for(let j=0;j<Q[a].length;j++)d+=pop(Q[a][j]^Q[b][j]);const v=a%4,w=b%4;minima[v][w]=minima[w][v]=Math.min(minima[v][w],d);}
const checks=[minima[0][2],minima[1][3],minima[0][1],minima[1][2],minima[2][3],minima[0][3]];
if(checks[0]<79||checks[1]<79||checks.slice(2).some(d=>d<43))throw Error("invalid bank"); D.push(checks);
}
if(bank.length!==203||bank.slice().sort((a,b)=>a-b).join()!==U.slice().sort((a,b)=>a-b).join())throw Error("final bank");
return {D,branches,common:i.length,extra,need,close:close.length};
```
