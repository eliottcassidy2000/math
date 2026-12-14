# A 636-row certificate for the 167-state mixed Fermat repair neighborhood

At the mixed quotient endpoint of 68,400 wrong replies, keep every nonconstant large slot and the 21 marked small slots. From the known 205-slot small bank there are six [one-step 204-slot repairs](https://github.com/eliottcassidy2000/math/blob/4ee53829e3429a75a7aa16f3ec8b18be353e04df/research/fermat_mixed_endpoint_204_slots_exact_local_repair_20261214.md). Their exact neutral one-slot exchange counts are **27, 11, 9, 57, 41, 22** in the source's order. The resulting **167 banks are all distinct**. None admits a two-out/one-in move to 203. This agrees with the independent [three-out/two-in obstruction](https://github.com/eliottcassidy2000/math/blob/81475574abc214e3942c6bff11c78bc2ac32dd9b/research/fermat_mixed_endpoint_204_three_out_two_in_exclusion_20261214.md), while giving the entire first neutral neighborhood and a smaller common ledger for checking it. No claim is made for two neutral swaps or all 204-slot banks.

## Why 636 named rows suffice for the whole neighborhood

The exact [CRT handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md) requires 79 on the two opposite-residue rectangles and 43 on the four adjacent ones. At the mother bank the adjacent minima are at least 70, so five deletions cannot threaten them. On an opposite-residue pair, every single deletion costs at most one. The combination of two-out/one-in, one-out/one-in, then two-out/one-in removes at most five mother-bank separations before crediting any additions. An old distance at least 84 therefore stays safe even if those additions contribute nothing. Exactly 636 of the 198,450 opposite-residue pairs have old distance at most 83. Compute this band once and update named row distances using the actual changed columns. In particular every neutral-neighbor row at distance 79 or 80 lies in this original band.

From a 204-slot seed, deleting a slot for a neutral move requires the new slot to hit every distance-79 row cut by that slot. A distance-80 row cannot acquire a debt on a neutral move. From any neutral neighbor, a net deletion of one is then checked by the same exact bitset intersection on its distance-79 and distance-80 rows after two proposed removals. These are row identities, not merely a count of near-minimum distances.

## Standalone replay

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

const fixes=[[182,90,759],[920,41,130],[920,681,572],[2103,398,779],[2269,2103,469],[2269,2103,1796]];
function one(B){
 const {near,words}=find(B,0), F=Uint32Array.from(words,z=>~z), out=[];F[width-1]&=(1<<(p%32))-1;
 for(const a of B)if(!mand.has(a)){
 const V=new Uint32Array(F);for(const r of near)if(take(r,a)){let good=0;for(let i=0;i<width;i++){V[i]&=r.z[i];good|=V[i];}if(!good)break;}
 for(let h=0;h<width;h++)for(let x=V[h];x;x&=x-1)out.push([a,h*32+31-Math.clz32(x&-x)]);
 }return out;
}
function step(K,near){
 const words=new Uint32Array(width);for(const k of K)words[k>>5]|=1<<(k&31);const noop=0,N=near.filter(x=>x.d===cap).length;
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



const BASE=find(K,4).near;if(BASE.length!==636)throw Error('old row band');
const pp=[3,0,4,1,2,5];const N=[];
for(const id of pp){const f=fixes[id],R=K.filter(k=>!f.slice(0,2).includes(k)).concat(f[2]);for(const [a,b] of one(R))N.push([f,a,b,R.filter(k=>k!==a).concat(b)]);}
if(N.length!==167||fixes.map(f=>one(K.filter(k=>!f.slice(0,2).includes(k)).concat(f[2])).length).join()!=="27,11,9,57,41,22")throw Error("neutral neighborhood");
let tested=0;const seen=new Set(),summary=[];for(const [f,a,b,B] of N){const key=B.slice().sort((x,y)=>x-y).join();if(seen.has(key))continue;seen.add(key);tested++;
const T=[];for(const r of BASE){const d=r.d-take(r,f[0])-take(r,f[1])+take(r,f[2])-take(r,a)+take(r,b);if(d<cap)throw Error("bad sideways"); if(d<=cap+1)T.push({...r,d});}
const Q=step(B,T);if(Q.fixes.length){const [c,d,e]=Q.fixes[0];return {tested,f,side:[a,b],exit:[c,d,e],bank:B.filter(k=>k!==c&&k!==d).concat(e),baseN:BASE.length};}}if(tested!==167)throw Error('dedup');return {tested,baseN:BASE.length};
```
