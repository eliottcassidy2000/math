# One nonconstant large-bank puncture is dominated at the mixed Fermat endpoint

**Result.** At 68,400 wrong replies for the quotient, a bank with exactly one nonconstant large-prime omission cannot beat the best bank with no such omissions. This holds with the 21 mandatory small slots, and also without mandatory slots. An independent **204-slot** small bank with no large punctures gives 274,380 total, matching the [simultaneous 204-slot result](https://github.com/eliottcassidy2000/math/blob/4ee53829e3429a75a7aa16f3ec8b18be353e04df/research/fermat_mixed_endpoint_204_slots_exact_local_repair_20261214.md) by a different replacement.

## Exact rectangle handoff
Keep the ordinary parameterization with large phase j mod 64, small phase i mod 1260, compatibility i≡j mod 4, and target quotient floor(j/4). A fixed two-prime bank has additive Hamming distance. In each pair of different CRT residues, the weakest cross-quotient large distance determines how much **every** small pair in that residue rectangle must supply. This equivalence follows because any small pair of the given residues is compatible with any large pair of those same residues. For matching residues, the large bank by itself already supplies the required 136801 unless two deletions both hit a critical lag-28 pair.

With all nonconstant large slots, the large minima are 136758 across adjacent CRT residues and 136722 across opposite residues. The lag-9 pairs (j,j+9) realize the adjacent minimum for every start residue. The lag-14 pairs (j,j+14) realize the opposite minimum in each start parity. The exact scan below finds, over every one of the 274,176 nonzero large slots:
- at least **one** cut in each of the four lag-9 start-residue groups;
- at least **six** cuts in each of the two lag-14 start-parity groups.

Consequently deleting any one nonzero large slot raises the small demand in **every** adjacent rectangle from 43 to 44 and in **every** opposite rectangle from 79 to 80. It raises each by exactly one: no pair distance can fall by more than one. A bank for this branch still works if the large slot is restored and any nonmandatory small slot is discarded. This preserves the total, keeping every required slot. There is always a nonmandatory small slot: already a single opposite rectangle demands distance 80, more than the 21 required slots. So a one-large-puncture branch is never strictly better. The statement does not require that a small bank for the unpunctured branch admit an inverse move.

In fact this inverse move fails for the explicit 204 below. There are 46 opposite-residue small pairs at distance 79. An added small slot would have to separate all 46. Their abstract constraint graph is bipartite (two different opposite residue pairs), but none of the 2,521 physical slots not already in the bank supplies such a cut. This only excludes extension of this particular bank by one slot.

## The two-puncture branch narrows
The [independent census of all 768 maximum punctures](https://github.com/eliottcassidy2000/math/blob/51a5f67d30eecdc810e41a95d1385454372933ba/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md) finds that both opposite demands become 81, and all adjacent demands become 45 in eleven of the twelve rotation orbits. These eleven are also dominated by the unpunctured branch: restore both omitted slots and delete any two nonmandatory small slots. For the exceptional orbit two adjacent rectangles need only 44. Restoring both large slots and deleting one small slot always works, so even that orbit can improve on the best unpunctured total by **at most one**. To improve at all, its distance-44 adjacent pairs must jointly forbid every pair of removable small slots: a pair of slots is forbidden only if both separate some distance-44 pair in a weakened rectangle. In particular if there are R removable small slots and fewer than ceil(binomial(R,2)/binomial(44,2)) such tight pairs, the exceptional branch is also dominated. This is a sufficient criterion for dominance, not a proof that the exceptional orbit never improves.

## Bank and exact replay
Start from the [205-slot full-large witness](https://github.com/eliottcassidy2000/math/blob/5f0dafc3bb8bb91a20646cad6fc78df8172dd25e/research/fermat_mixed_endpoint_global_274340_to_274381_20261214.md), drop **41, 920**, add **130**. Both opposite minima are 79. The adjacent minima in cyclic order are 71,69,72,73. The quotient-only total bracket using the [branch lower bounds](https://github.com/eliottcassidy2000/math/blob/3a4b15dba6d861126293dfbbb02e7ca89930532c/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md) is **274,340–274,380**. This does not concern primality.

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

const OLD=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513];
const K=[...OLD.filter(k=>k!==41&&k!==920),130];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}
const U=rows(p,1260,1260),V=rows(q,128,64),get=(a,k)=>(a[k>>5]>>>(k&31))&1;
const target=136801, F=Array.from({length:4},()=>Array(4).fill(999999));
for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)if(a>>2!==b>>2){
 let d=0;for(let i=0;i<V[a].length;i++)d+=pop(V[a][i]^V[b][i]);
 const i=a%4,j=b%4;F[i][j]=F[j][i]=Math.min(F[i][j],d);
}
if(F[0][2]!==136722||F[1][3]!==136722)throw Error("opposite-pair demand");
if(K.length!==204||new Set(K).size!==204||A.some(k=>!K.includes(k)))throw Error("inventory");
const mask=new Uint32Array(79);for(const k of K)mask[k>>5]|=1<<(k&31);
let min=Infinity;const mins=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++){
 const need=target-F[a%4][b%4];if(need<=0)continue;
 let c=0;for(let i=0;i<mask.length;i++)c+=pop((U[a][i]^U[b][i])&mask[i]);
 min=Math.min(min,c-need);mins[a%4][b%4]=mins[b%4][a%4]=Math.min(mins[a%4][b%4],c);if(c<need)throw Error(JSON.stringify({a,b,c,need}));
}

console.log({large:F,small:mins,min});

const tight=[];
for(let i=0;i<U.length;i++)for(let j=i+2;j<U.length;j+=4){let d=0;for(let a=0;a<mask.length;a++)d+=pop((U[i][a]^U[j][a])&mask[a]);if(d===79)tight.push([i,j]);}
const extensions=[];
for(let k=0;k<p;k++)if(!K.includes(k)&&tight.every(([i,j])=>get(U[i],k)!==get(U[j],k)))extensions.push(k);
if(tight.length!==46||extensions.length)throw Error("extension incidence");
const m9=[64,64,64,64],m14=[64,64];
for(let k=1;k<q;k++){
 let e=[0,0,0,0],f=[0,0];
 for(let i=0;i<64;i++){e[i%4]+=get(V[i],k)^get(V[(i+9)%64],k);f[i%2]+=get(V[i],k)^get(V[(i+14)%64],k);}
 e.forEach((z,i)=>m9[i]=Math.min(m9[i],z));f.forEach((z,i)=>m14[i]=Math.min(m14[i],z));
}
if(m9.join()!=="1,1,1,1"||m14.join()!=="6,6")throw Error("single-puncture footprints");
console.log({slots:K.length, tight:tight.length,extensions:extensions.length,m9,m14});

```
