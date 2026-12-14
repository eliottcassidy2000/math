# 205 small slots with the full nonconstant large Fermat bank

**New construction.** At 68,400 wrong replies, the mixed-prime quotient can be recovered with **274,381 total distinct slots**: all 274,176 nonconstant raw slots at 274177 and the 205 small-prime slots given below, including all 21 mandatory slots. The previous 207-small-slot bank gave 274,383 total. This is quotient recovery only. It makes no statement about primality or full-phase recovery at this error budget.

Combine this witness with [the verified global lower bound of 274,340](https://github.com/eliottcassidy2000/math/blob/3a4b15dba6d861126293dfbbb02e7ca89930532c/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md). Those branch certificates reuse the [weighted orbit ledgers](https://github.com/eliottcassidy2000/math/blob/1de0f0167127095efe954efbe51abddb7e251c1f/research/fermat_mixed_ceiling_small_bank_169_to_209_20261214.md) to give lower bounds of 164, 166 and 169 small slots when respectively zero, one and two nonconstant large slots are omitted; no more than two can be omitted at this error budget. The resulting total bracket is **274,340–274,381**. This does not establish which large-slot omission policy attains the eventual optimum.

## Verification

The target distance 2·68400+1 is 136801. Ignore same-quotient pairs. The full nonconstant large bank by itself meets the target for matching CRT residues (minimum 136802 there). Its weakest cross-quotient distance is 136758 across adjacent residues and 136722 across opposite residues. Thus the small bank owes 43 and 79 separations respectively. Its actual opposite-residue minima are both 79, and its four adjacent-residue minima are 73 (0–1), 70 (1–2), 72 (2–3), and 74 (3–0).

The witness starts with the earlier 209-slot bank for a large bank punctured at two nonconstant slots. Restoring those large columns reduces the deficit in every opposite-residue rectangle by two. That permits deletions and replacement swaps in the small bank. The proof needs only the explicit 205-slot list and the six-rectangle verification. It does not rely on the heuristic swap search.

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

const K=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}
const U=rows(p,1260,1260),V=rows(q,128,64),get=(a,k)=>(a[k>>5]>>>(k&31))&1;
const target=136801, F=Array.from({length:4},()=>Array(4).fill(999999));
for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)if(a>>2!==b>>2){
 let d=0;for(let i=0;i<V[a].length;i++)d+=pop(V[a][i]^V[b][i]);
 const i=a%4,j=b%4;F[i][j]=F[j][i]=Math.min(F[i][j],d);
}
if(F[0][2]!==136722||F[1][3]!==136722)throw Error("opposite-pair demand");
if(K.length!==205||new Set(K).size!==205||A.some(k=>!K.includes(k)))throw Error("inventory");
const mask=new Uint32Array(79);for(const k of K)mask[k>>5]|=1<<(k&31);
let min=Infinity;const mins=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++){
 const need=target-F[a%4][b%4];if(need<=0)continue;
 let c=0;for(let i=0;i<mask.length;i++)c+=pop((U[a][i]^U[b][i])&mask[i]);
 min=Math.min(min,c-need);mins[a%4][b%4]=mins[b%4][a%4]=Math.min(mins[a%4][b%4],c);if(c<need)throw Error(JSON.stringify({a,b,c,need}));
}

console.log({large:F,small:mins,min});

```
