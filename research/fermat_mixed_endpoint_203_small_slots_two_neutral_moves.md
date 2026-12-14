# Two neutral moves reach a 203-slot small bank at the mixed ceiling

Keep every nonconstant large-prime slot and all 21 mandatory small-prime slots. **203 small slots suffice**, making **274,379 total**, for the quotient at 68,400 wrong replies. With the [existing global lower bound](https://github.com/eliottcassidy2000/math/blob/3a4b15dba6d861126293dfbbb02e7ca89930532c/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md), this gives the fixed-bank bracket 274,340–274,379. This is not a full CRT phase decoder.

Start at the 205-slot list in the [local-repair census](https://github.com/eliottcassidy2000/math/blob/4ee53829e3429a75a7aa16f3ec8b18be353e04df/research/fermat_mixed_endpoint_204_slots_exact_local_repair_20261214.md). Apply these changes in order; the last column lists the six residue-pair minima in order 01,02,03,12,13,23.

| Remove | Add | Small slots | Six minima |
|---|---|---:|---|
| 920, 681 | 572 | 204 | 71,79,73,70,79,72 |
| 812 | 2346 | 204 | 72,79,73,69,79,72 |
| 1802 | 1261 | 204 | 73,79,72,68,79,72 |
| 770, 217 | 2355 | **203** | 72,79,72,66,79,71 |

The two equal-size moves activate a descent that neither alone supplies. The [independent three-out/two-in exclusion](https://github.com/eliottcassidy2000/math/blob/81475574abc214e3942c6bff11c78bc2ac32dd9b/research/fermat_mixed_endpoint_204_three_out_two_in_exclusion_20261214.md) is consistent with this: our net move from the first row to the last is four-out/three-in. The actual path stays feasible at every step. On the full large bank the [residue handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/a9c375738d52f203e1c31ce2e63c236f8ed84bbf/abstract-concepts/fermat-phase-quotient/ceiling-small-bank-residue-debit.md) requires 79 on the opposite rectangles and 43 on the adjacent ones. The replay verifies all six at each stage; the search is not used as a correctness premise.

**Search rule.** For a given bank, take the set T of opposite-residue pairs at distance 79. Write S_k for the pairs separated by raw column k. A one-for-one move a→b preserves distance on the opposite rectangles exactly when T∩S_a ⊆ S_b; all other pairs have a bit in reserve. For a later two-out one-in move, two removed columns must have disjoint cuts on T. The new column must cover their union on T and their intersection on the pairs at distance 80. Thus one can look for a path of equal-size feasible moves before retesting descent, using bitsets on just the named residual pairs. The wide adjacent margin makes the adjacent rectangles harmless during this small-path search, but they remain part of the full witness replay.

**Archive draws.** The [exact tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) suggests distinguishing the exchange graph from the objective values at its vertices. The [Petersen local probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) similarly keeps named contacts rather than just how many contacts are tight. The [pair-sum runner calculation](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) motivates an exact replay on the actual named boundaries of the candidate. These are structural parallels, not implications about the original conjectures.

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
```
