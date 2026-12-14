# A residue-orbit certificate raises the mixed Fermat endpoint bound to 169

**Fixed-large-bank result.** Keep the large-prime bank consisting of all raw slots except 0, 257, and 95373, and keep the 21 mandatory slots at 2521. For correction of **68,400 wrong replies in the quotient**, the minimum total number of small-prime slots lies in **169–209**. This improves the [162 lower bound](https://github.com/eliottcassidy2000/math/blob/ac700063cc5af0c05843c0aec258c2398fcdc7c6/research/fermat_quotient_ceiling_small_bank_162_to_218.md) and the [213-slot construction](https://github.com/eliottcassidy2000/math/blob/40612e3fb7461e18737447a2c1740c432e003cee/research/fermat_mixed_ceiling_small_rail_158_213_20261214.md). The claim is for this prescribed large bank and the quotient, not the full phase, an adaptive protocol, or primality.

The exact [six-rectangle handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md) gives a required small-prime distance of 45 on adjacent CRT residue classes and 81 on opposite ones. We verify the 209-slot list below against every required pair in these rectangles. The list includes all 21 mandatory slots. It came from repeatedly dropping a slot and then searching swaps scored on tiers of near-violated opposite-residue pairs. Search heuristics are not used in its verification.

## A weighted pair orbit is paid in full, irrespective of where a slot lies in its own orbit

Use the [exact small-prime rotation](https://github.com/eliottcassidy2000/math/blob/f67ced0b38ac2df372be8e5623ecf72e5dde240c/research/fermat_raw_query_bank_time_dihedral_symmetries_20261214.md): adding 12 to the local phase multiplies a raw slot by 4^12. The shift has order 105. Every nonzero small raw slot lies in one of 24 multiplicative orbits of length 105; zero cannot help. For an opposite-residue phase pair (i,j), demand 81 separations on each of its 105 simultaneously translated copies. Assign a nonnegative integer weight to the entire translated pair orbit. A raw slot then pays exactly as much as every other slot in its raw orbit, even though using a selected subset of that orbit need not satisfy the individual pairs uniformly.

Take two exact weight lists in the replay. They use respectively 23 opposite-residue pair orbits. A bank of at most 168 slots has at most 147 nonmandatory slots. Split on the number of **added** slots from the raw orbit represented by 2:

* **At most six**: cap the number of charges available from that orbit at six, credit all mandatory slots, and pay the 147 largest remaining legal charges. With the first weights this falls short by **435,376**.
* **At least seven**: reserve seven of that orbit, then credit the 140 largest remaining charges and all mandatory slots. With the second weights this falls short by **1,172,940**.

Within each case this is an upper bound on what any such bank can pay, because we sort distinct available slots after the orbit restriction. The two cases exhaust every integer choice. Thus 168 slots cannot suffice. The weight lists were discovered via the dual of the orbit-averaged covering relaxation, with the branch on the raw orbit count. Only the integer checks below are required, not the optimality of the linear program. The switch from individual pair ranks to full translated pair orbits resembles [the shared-lag physical certificate](https://github.com/eliottcassidy2000/math/blob/ebf7dbdaa27a1f9e940650e2960170814560c986/research/fermat_phase_weighted_physical_gap_cut_lower_bounds_20261214.md), but the covering variables and the integrality split here are on actual small-prime slot counts.

## Exact replay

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

const K=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,166,182,190,197,199,201,208,215,217,244,262,263,265,282,290,301,315,317,370,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,561,570,592,630,635,647,654,672,681,687,689,704,706,723,724,728,736,754,761,768,773,776,778,786,793,802,813,824,848,892,894,895,903,911,920,926,943,958,961,1017,1046,1053,1070,1092,1100,1103,1123,1131,1164,1194,1199,1210,1211,1219,1220,1225,1237,1242,1252,1259,1270,1287,1293,1307,1336,1347,1356,1366,1372,1378,1379,1395,1407,1425,1477,1482,1484,1485,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1773,1777,1786,1794,1798,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,2037,2051,2066,2072,2073,2079,2096,2103,2109,2131,2132,2144,2151,2157,2193,2199,2219,2226,2228,2233,2255,2259,2268,2269,2270,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2435,2480,2491,2493,2501,2513];
const L=[[4,170,45497],[1,1139,57730],[4,1202,116950],[0,430,16780],[0,746,60896],[9,179,3996],[1,487,171867],[5,1163,14406],[5,611,218841],[0,174,65162],[1,271,127883],[8,1058,64317],[4,1070,181144],[0,458,112705],[1,1239,9027],[1,19,142747],[0,1082,171382],[8,470,98310],[4,242,12418],[5,987,78592],[0,918,360],[8,450,113858],[0,594,191364]],H=[[9,283,30087],[1,19,243376],[4,934,29591],[4,582,30524],[4,1070,51419],[8,450,8884],[0,174,68366],[0,594,161305],[8,1058,241035],[9,179,33536],[0,1082,83373],[0,746,124217],[5,987,75871],[4,1202,139622],[0,430,4247],[1,195,6042],[1,1139,89342],[1,487,53373],[1,271,20848],[0,918,190005],[5,611,160921],[4,966,218511],[4,806,5009]];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}
const U=rows(p,1260,1260),V=rows(q,128,64),get=(a,k)=>(a[k>>5]>>>(k&31))&1;
const target=136801, F=Array.from({length:4},()=>Array(4).fill(999999));
for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)if(a>>2!==b>>2){
 let d=0;for(let i=0;i<V[a].length;i++)d+=pop(V[a][i]^V[b][i]);
 for(const k of [0,257,95373])d-=get(V[a],k)^get(V[b],k);
 const i=a%4,j=b%4;F[i][j]=F[j][i]=Math.min(F[i][j],d);
}
if(F[0][2]!==136720||F[1][3]!==136720)throw Error("opposite-pair demand");
if(K.length!==209||new Set(K).size!==209||A.some(k=>!K.includes(k)))throw Error("inventory");
const mask=new Uint32Array(79);for(const k of K)mask[k>>5]|=1<<(k&31);
let min=Infinity;
for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++){
 const need=target-F[a%4][b%4];if(need<=0)continue;
 let c=0;for(let i=0;i<mask.length;i++)c+=pop((U[a][i]^U[b][i])&mask[i]);
 min=Math.min(min,c-need);if(c<need)throw Error(JSON.stringify({a,b,c,need}));
}
const g=sqpow(4,12,p), mark=new Uint8Array(p), orbs=[];
for(let k=1;k<p;k++)if(!mark[k]){
 let j=k,s=[];do{mark[j]=1;s.push(j);j=j*g%p;}while(j!==k);
 if(s.length!==105)throw Error("orbit");orbs.push(s);
}
if(orbs.length!==24||orbs[1][0]!==2)throw Error("orbit index");
const mandatory=new Set(A);
function certify(W,limited){
 const score=k=>W.reduce((s,[i,j,c])=>s+c*(get(U[i],k)^get(U[j],k)),0);
 const need=W.reduce((s,[i,j,c])=>{
  if((j-i+1260)%4!==2||i>=12||c<0)throw Error("weight");
  return s+c*81*105;
 },0);
 let M=147,paid=0,charges=[];
 for(let i=0;i<24;i++){
  const O=orbs[i],w=O.reduce((s,k)=>s+score(k),0);
  let n=O.filter(k=>!mandatory.has(k)).length;paid+=(105-n)*w;
  if(i===1){if(limited)n=Math.min(n,6);else{n-=7;M-=7;paid+=7*w;}}
  charges.push(...Array(n).fill(w));
 }
 charges.sort((a,b)=>b-a);
 return need-paid-charges.slice(0,M).reduce((a,b)=>a+b,0);
}
const bounds=[certify(L,true),certify(H,false)];
if(bounds.join()!=="435376,1172940")throw Error(JSON.stringify(bounds));
console.log({large:F,min,bounds});

```
