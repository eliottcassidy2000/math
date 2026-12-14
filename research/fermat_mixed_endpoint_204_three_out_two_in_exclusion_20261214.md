# A three-out/two-in exclusion around six 204-slot mixed endpoint banks

**Scope.** At 68,400 wrong replies, the full nonconstant large-prime bank and the 21 mandatory small-prime slots are fixed. Each of the six 204-slot small banks in [Lagrange's exact two-out/one-in scan](https://github.com/eliottcassidy2000/math/blob/4ee53829e3429a75a7aa16f3ec8b18be353e04df/research/fermat_mixed_endpoint_204_slots_exact_local_repair_20261214.md) has **no** three-out/two-in move yielding a 203-slot bank. This is not a global 204-slot lower bound. It also excludes an arbitrary neutral one-slot substitution followed by a two-out/one-in improvement from these six seeds: their combined change has at most three removals and two insertions, and cancellations reduce to the already excluded smaller moves.

## Exact two-addition repair criterion

With these seeds the adjacent CRT distance has more than three spare separations, so only opposite pairs at distance 79, 80 or 81 need to be kept. If a deletion triple cuts a distance-79 row three times, reject immediately. For every other triple, a debt-two row forces both additions to be in its separator bitset. Intersect those sets with the unused physical slots to obtain a common available pool. A debt-one row requires at least one addition to lie in its separator bitset. For each possible first addition from that pool, intersect the pool against precisely the debt-one rows the first addition does not pay. The result, restricted to larger slot addresses to avoid duplication, is exactly the set of second additions. There is no proxy objective or symmetry assumption in the exclusion.

| Remove in Lagrange's 205-to-204 patch | Add | Near rows | Triples surviving the debt-three test | Nonempty common pools | 203-slot repairs |
|---|---:|---:|---:|---:|---:|
| 90, 182 | 759 | 288 | 73366 | 4370 | 0 |
| 41, 920 | 130 | 267 | 60877 | 2717 | 0 |
| 681, 920 | 572 | 271 | 47814 | 2147 | 0 |
| 398, 2103 | 779 | 265 | 89733 | 9641 | 0 |
| 2103, 2269 | 469 | 286 | 80875 | 5443 | 0 |
| 2103, 2269 | 1796 | 287 | 62559 | 3187 | 0 |

Across these seeds there are 27,505 debt-two-compatible triples; every one loses at the two-column covering test. This isolates the next genuine degree of freedom: a move using at least four deletions/three additions, or a bank not descended from these six one-step repairs.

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



function exact(K){
 const {near,words}=find(K,2);
 const Q=K.filter(k=>!mand.has(k)), N=near.filter(x=>x.d===79);
 const T=Q.map(k=>N.reduce((m,r,j)=>m|(BigInt(take(r,k))<<BigInt(j)),0n));
 const L=Q.map(k=>near.map(r=>take(r,k)));
 const all=Array.from(words,a=>~a>>>0);all[width-1]&=(1<<(p%32))-1;
 const I=[],bitset=new Uint32Array(width),Y=new Uint32Array(width);
 let surviving=0,nonempty=0,fixes=0;
 const subset=(X,Z)=>{let m=0;for(let x=0;x<width;x++){X[x]&=Z[x];m|=X[x];}return m!==0;};
 for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++){
  const both=T[i]&T[j];
  for(let k=0;k<j;k++){
   if(both&T[k])continue;
   surviving++;bitset.set(all);I.length=0;let ok=true;
   for(let a=0;a<near.length;a++){
    const debt=L[i][a]+L[j][a]+L[k][a]-(near[a].d-79);
    if(debt===1)I.push(a);
    if(debt===2&&!subset(bitset,near[a].z)){ok=false;break;}
   }
   if(!ok)continue;nonempty++;
   for(let a=0;a<width;a++)for(let z=bitset[a];z;z&=z-1){
    const u=a*32+31-Math.clz32(z&-z);Y.set(bitset);
    for(let r of I)if(!take(near[r],u)&&!subset(Y,near[r].z))break;
    for(let b=a;b<width;b++){
     let zz=Y[b];if(a===b){const ix=u&31;zz=ix===31?0:zz&(~0<<(ix+1));}
     if(zz)fixes+=pop(zz);
    }
   }
  }
 }
 return [near.length,surviving,nonempty,fixes];
}
const patches=[[90,182,759],[41,920,130],[681,920,572],[398,2103,779],[2103,2269,469],[2103,2269,1796]];
const out=patches.map(([a,b,c])=>exact(K.filter(k=>k!==a&&k!==b).concat(c)));
if(JSON.stringify(out)!=="[[288,73366,4370,0],[267,60877,2717,0],[271,47814,2147,0],[265,89733,9641,0],[286,80875,5443,0],[287,62559,3187,0]]")throw Error("census");
console.log(out);
```

## Archive crossings
- [Independent dual-number audit of exceptional collision periods](https://github.com/eliottcassidy2000/math/blob/7f90340ccf9c67b6e6204b0ed9f823a982438c98/04-computation/overnight8_20260906_jc_collision_period_audit.py)
- [Periodic three-color cap on a single lattice norm layer](https://github.com/eliottcassidy2000/math/blob/9269dd9e52ef404a56206eaa9f5b7136e0e0e9e5/01-canon/theorems/THM-419-2d-lattice-chromatic-cap.md)
- [Chan–Pak fixed-apex inverse retaining marks until they determine a literal witness](https://github.com/eliottcassidy2000/math/blob/94e3ca9e045266b3f71351b799415f820a9bf268/05-knowledge/results/session216_overnight_constructions_20261107/README.md)
