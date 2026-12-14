# A 204-slot small bank and an exact local-repair census

**Finite-exact construction.** At the mixed-prime quotient ceiling of 68,400 wrong replies, keep every nonconstant large-prime slot and use **204** small-prime slots, including the 21 mandatory ones. The total is **274,380**. Start from [Gauss's 205-slot witness](https://github.com/eliottcassidy2000/math/blob/5f0dafc3bb8bb91a20646cad6fc78df8172dd25e/research/fermat_mixed_endpoint_global_274340_to_274381_20261214.md), remove **398 and 2103**, and add **779**. This improves the upper bound by one; the [global lower bound](https://github.com/eliottcassidy2000/math/blob/3a4b15dba6d861126293dfbbb02e7ca89930532c/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md) remains 274,340. Neither result concerns full CRT phase recovery or primality.

## Why the two-out one-in scan is exact

By [CRT rectangular handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md), the small bank owes 79 separations on opposite-residue pairs and 43 on adjacent-residue pairs. All adjacent minima start at 70 or higher, so they cannot become binding in this scan, even after two repairs. Opposite-residue pairs at distance ≥81 are also irrelevant to a two-deletion move. Of 198,450 opposite-residue pairs, the original bank has 22 at distance 79 and 67 at 80.

For each named deletion pair, subtract its contribution from each distance-79 or distance-80 row. A debt of two is impossible to repair by one new column. For each row with debt one, take the bitset of every available raw column separating that named pair. Intersect these sets. Membership in the intersection is **necessary and sufficient**; we do not treat columns with the same initial score as interchangeable. The entire census is:

| Remove | Add | Number of opposite pairs now at 79 |
|---|---:|---:|
| 90,182 | 759 | 44 |
| 41,920 | 130 | 46 |
| 681,920 | 572 | 51 |
| 398,2103 | 779 | 42 |
| 2103,2269 | 469 | 43 |
| 2103,2269 | 1796 | 46 |

**None of these six 204-slot banks admits a further two-out one-in improvement.** This does not rule out reaching a smaller bank by a wider swap or first moving sideways to another bank of the same size. The blocking profile depends on the actual rows and columns, not only the width. For a wider swap, debt-one rows become an OR constraint on the new columns, while debt-two rows force both new columns to cut; this is the exact search frontier rather than a guarantee of improvement.

The replay enumerates the local moves and then recomputes the large-prime and small-prime rectangle minima for the displayed witness without using the search result as evidence.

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
function step(K){
 const {near,words}=find(K,1),N=near.filter(x=>x.d===cap).length;
 const sel=K.filter(x=>!mand.has(x)), left=new Uint32Array(width);
 let fixes=[];
 for(let a=0;a<sel.length;a++)for(let b=0;b<a;b++){
  let kills=false;
  for(let w=0;w<width;w++)left[w]=~words[w];
  left[width-1]&=(1<<(p%32))-1;
  for(const r of near){
   const n=take(r,sel[a])+take(r,sel[b]),debt=n-(r.d-cap);
   if(debt>1){kills=true;break;}
   if(debt===1)for(let w=0;w<width;w++)left[w]&=r.z[w];
  }
  if(kills)continue;
  for(let w=0;w<width;w++)for(let x=left[w];x;x&=x-1){
   const k=w*32+31-Math.clz32(x&-x);
   fixes.push([sel[a],sel[b],k]);
  }
 }
 return {N,n:near.length,fixes};
}


const got=step(K);
const expect=[[182,90,759],[920,41,130],[920,681,572],[2103,398,779],[2269,2103,469],[2269,2103,1796]];
if(got.N!==22||got.n!==89||JSON.stringify(got.fixes)!==JSON.stringify(expect))throw Error("first patch census");
const counts=[];
for(const [a,b,c] of got.fixes){
 const T=K.filter(x=>x!==a&&x!==b).concat(c);
 const q=step(T);if(q.fixes.length)throw Error("unexpected second patch");
 counts.push(q.N);
}
if(counts.join()!=="44,46,51,42,43,46")throw Error("critical counts");
K=K.filter(x=>x!==2103&&x!==398).concat(779);
if(K.length!==204||new Set(K).size!==204||A.some(k=>!K.includes(k)))throw Error("slots");
const V=rows(q,128,64);
const F=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)if(a>>2!==b>>2){
 let d=0;for(let j=0;j<V[a].length;j++)d+=pop(V[a][j]^V[b][j]);
 F[a%4][b%4]=F[b%4][a%4]=Math.min(F[a%4][b%4],d);
}
const want=[[0,43,79,43],[43,0,43,79],[79,43,0,43],[43,79,43,0]];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(136801-F[a][b]!==want[a][b]&&a!==b||a===b&&F[a][b]<136801)throw Error("large debts");
const B=new Uint32Array(M[0].length);
for(const k of K)B[k>>5]|=1<<(k&31);
const occupied=Array.from(B,(_,i)=>i).filter(i=>B[i]);
const D=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<1260;a++)for(let b=a+1;b<1260;b++)if(a%4!==b%4){
 let d=0;for(const j of occupied)d+=pop((M[a][j]^M[b][j])&B[j]);
 D[a%4][b%4]=D[b%4][a%4]=Math.min(D[a%4][b%4],d);
}
if(D[0][2]!==79||D[1][3]!==79||D.some((z,i)=>z.some((v,j)=>i!==j&&v<want[i][j])))throw Error("small debt");
console.log({tot:274176+K.length,D,counts});
```
