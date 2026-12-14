# The small-prime cost at the mixed Fermat quotient endpoint
2026-12-14. Fixed distinct, nonadaptive slots; recover the quotient only.

The [mixed endpoint proof](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md) attains 68,400 wrong replies with three large slots omitted. Fix its named omission set `{0,257,95373}` and retain all 21 marked small slots. The minimum number of further small slots is in **[141, 195]**. The upper witness keeps 216 small slots altogether, with the same optimal number of large slots. The small-slot minimum is not proved, and the lower bound here does not assert the same figure for every other large bank.

## Exact separation into four CRT residue types

Write a phase as `(a,b)`, with `a mod 4 = b mod 4` and target quotient `floor(b/4)`. The full Hamming distance for two phases is the sum of their distances in the two banks. For each residue pair `r,s`, take the minimum large-bank distance over pairs of different quotients with those residues. The small-bank distance must compensate the positive deficit from 136801. The replay computes the whole large-bank matrix after the three omissions. The deficit is zero on the diagonal, 45 on adjacent residues, and 81 on opposite residues. Every off-diagonal requirement is necessary as well as sufficient: any pair of small addresses of those residues can be glued to the large pair attaining that minimum. No product search on all pairs of CRT phases is needed.

## Lower certificate and witness

For a small slot let `c_r` count its ones among 315 addresses of residue `r`. Its total contribution on the two opposite-residue rectangles is the sum, for `r=0,1`, of `315(c_r+c_{r+2})-2c_r c_{r+2}`. The rectangles require `2*315^2*81=16074450` separations. The retained slots plus the 140 best distinct additions give only 16019409. Thus at least 141 are needed. For the explicit upper bank, the replay directly checks every cross-residue pair. The decomposition is reusable: a hard global minimum-distance constraint for compatible two-bank labels becomes six rectangular local constraints, weighted by the other bank's weakest compatible pair. The weights change when physical slots are removed, even when the quotient partition stays fixed.

## Standalone JavaScript replay

```js
const p=274177; function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const cols=new Uint32Array(2*p),bits=(k,i)=>cols[2*k+(i>>>5)]>>>(i%32)&1;
for(let i=0;i<64;i++){const n=i+8,a=pow(2,pow(2,n-1,128),p),C=pow(2,2*n+3,p),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])cols[2*k+(i>>>5)]|=1<<(i%32);x+=C;if(x>=p)x-=p;}}


const keepB=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const del=[0,257,95373], A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961,1,3,5,6,8,9,10,12,14,15,16,18,19,21,23,24,26,27,28,29,30,32,33,36,37,38,39,41,42,43,44,46,47,49,50,51,52,53,54,55,56,57,59,60,62,64,65,67,68,70,71,75,76,80,81,82,83,84,85,87,88,89,90,92,93,94,95,97,98,99,100,102,103,105,106,107,108,110,111,112,114,117,118,119,121,123,124,125,126,127,129,130,132,134,135,137,138,139,140,142,143,145,146,148,149,150,151,152,153,155,156,157,159,161,162,165,166,167,169,170,171,172,173,175,176,177,178,179,181,182,184,185,188,189,190,193,194,195,197,198,199,200,201,202,203,204,205,206,207,208,209,210,211,212,213,214,215,216,218,219,1455,2055,1075,2361,869,849,692,2182,1045,915,2510,1423,2292,1682,2014,1896,2279,851,617,1489,1162,1815,743,591,954,1472,1296,2184,1565,1276,1356,2334,1607,450,476];
const keep=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
function assert(c){if(!c)throw Error('certificate');}
assert(new Set(A).size===216&&keep.every(k=>A.includes(k))&&keepB.every(k=>!del.includes(k)));
const bank=Array.from({length:64},()=>new Uint32Array(Math.ceil(p/32)));
for(let i=0;i<64;i++)for(let k=0;k<p;k++)if(bits(k,i))bank[i][k>>>5]|=1<<(k%32);
const T=Array.from({length:4},()=>[0,0,0,0]);
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>>2)!==(j>>>2)){
  let d=0;for(let h=0;h<bank[i].length;h++)d+=pop(bank[i][h]^bank[j][h]);
  for(const k of del)d-=bits(k,i)^bits(k,j);
  if(i%4===j%4)assert(d>=136801);
  T[i%4][j%4]=T[j%4][i%4]=Math.max(T[i%4][j%4],136801-d);
}
assert(JSON.stringify(T)===JSON.stringify([[0,45,81,45],[45,0,45,81],[81,45,0,45],[45,81,45,0]]));
const pA=2521,sqA=new Uint8Array(pA),M=Math.ceil(A.length/32);
for(let i=0;i<pA;i++)sqA[i*i%pA]=1;
const small=Array.from({length:1260},()=>new Uint32Array(M));
const counts=Array.from({length:pA},()=>[0,0,0,0]);
const sub=new Map(A.map((k,j)=>[k,j]));
for(let i=0;i<1260;i++){const n=i+8,a=pow(2,pow(2,n-1,1260),pA),C=pow(2,2*n+3,pA),F=(a*a+1)%pA;
 for(let k=0;k<pA;k++){const x=(a+1+C*k)%pA;if(!sqA[(x*x%pA-F+pA)%pA])continue;
 counts[k][i%4]++;const j=sub.get(k);if(j!==undefined)small[i][j>>>5]|=1<<(j%32);}}
for(let i=0;i<1260;i++)for(let j=i+1;j<1260;j++)if(i%4!==j%4){
 let d=0;for(let h=0;h<M;h++)d+=pop(small[i][h]^small[j][h]);assert(d>=T[i%4][j%4]);
}
const score=counts.map(c=>315*(c[0]+c[2])-2*c[0]*c[2]+315*(c[1]+c[3])-2*c[1]*c[3]);
const old=keep.reduce((s,k)=>s+score[k],0),rest=score.filter((v,k)=>!keep.includes(k)).sort((a,b)=>b-a);
assert(old===2084381);
assert(old+rest.slice(0,140).reduce((a,b)=>a+b,0)===16019409);
assert(16019409<2*315*315*81);

```
