# The mixed endpoint orbit-count relaxation stops at 169

With the maximum-saving large-bank puncture at 68,400 wrong replies, the integer **orbit-count relaxation** for small probes has exact optimum **169 slots**. This is not a 169-slot physical bank. It is a limitation of arguments that aggregate all simultaneous 12-step rotations of each CRT-residue pair before constraining the bank.

## The integer occupancy certificate

Use the [six-rectangle handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md). The required distances are 81 at opposite residues and 45 at adjacent ones for the prescribed puncture. Multiplication by 4^12 modulo 2521 partitions the nonzero raw slots into 24 orbits of 105 slots. Summing a named pair constraint over 105 simultaneous 12-step phase shifts makes a selected slot's contribution depend only on its orbit. Introduce an integer occupancy per orbit, at least its mandatory count and at most 105. This is the relaxation: it forgets the relative positions of the occupied slots within an orbit. The existing [split orbit certificate](https://github.com/eliottcassidy2000/math/blob/1de0f0167127095efe954efbe51abddb7e251c1f/research/fermat_mixed_ceiling_small_bank_169_to_209_20261214.md) proves that 168 or fewer are impossible even here.

In increasing order of raw orbit representatives, the **additional** occupancies
```
3,8,1,7,6,9,9,3,3,8,7,4,6,9,4,9,6,9,7,6,4,7,6,7
```
sum to 148, for 169 with the 21 old slots. For every opposite-residue pair orbit the required sum is 8505, and this profile pays at least **8506**. At adjacent residues the target is 4725, and the profile pays at least **8364**. All slots are credited by their actual orbit and all named residue-pair orbits are audited.

Only two unoriented opposite-residue pair orbits attain 8506: the orbits of (4,582) and (5,1163). At their exact occupancy, any physical realization would have 104 translated pairs at distance 81 and one at 82 in each of those orbits. A proposed lift has to place those two single exceptional increments, rather than merely meeting the summed budget. A stronger proof could constrain positions inside an orbit or exploit coupling between the lifted pair signals.

This is the same distinction as the [Paley difference-set lift](https://github.com/eliottcassidy2000/math/blob/bddbf855e72dd7a16bc4499d2ba9fca72caa4609/research/clebsch_dihedral_support_relative_difference_sets_20261214.md): the projected count may be feasible while the upstairs signs cannot be placed. Here **no such nonlift theorem** is claimed.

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
const p=2521,S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S)),get=(a,k)=>a[k>>5]>>>(k&31)&1;
const g=sqpow(4,12,p),seen=new Uint8Array(p),orbs=[];
for(let k=1;k<p;k++)if(!seen[k]){let j=k,o=[];do{seen[j]=1;o.push(j);j=j*g%p;}while(j!==k);orbs.push(o);}
const counts=[3,8,1,7,6,9,9,3,3,8,7,4,6,9,4,9,6,9,7,6,4,7,6,7],req=81*105;
const fs=A.reduce((z,k)=>(z.add(k),z),new Set), base=orbs.map(o=>o.filter(k=>fs.has(k)).length);
let min=Infinity,max=-1,at=[],n=0,adj=Infinity;
for(let i=0;i<12;i++)for(let j=0;j<1260;j++)if((j-i+1260)%4!==0){
 let d=0;
 for(let t=0;t<24;t++){let w=0;for(const k of orbs[t])w+=get(U[i],k)^get(U[j],k);d+=w*(base[t]+counts[t]);}
 if((j-i+1260)%4!==2){adj=Math.min(adj,d);continue;}
 if(d<min){min=d;at=[];}if(d===min)at.push([i,j]);
 max=Math.max(d,max);n++;
}
const out={adj,roots:orbs.map(o=>o[0]),base,total:counts.reduce((z,x)=>z+x,0)+21,n,min,max,minpairs:at.slice(0,5),minCount:at.length};
if(out.total!==169||out.min!==8506||out.adj!==8364||out.minCount!==4)throw Error(JSON.stringify(out));
```
