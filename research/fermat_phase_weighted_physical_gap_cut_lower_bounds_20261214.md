# Weight the physical phase gaps to strengthen Fermat repair lower bounds

**Exact fixed-bank lower bounds.** Keep the original ten slots at 274177 and the two added slots 133547, 135026. To correct s wrong readings of the sixteen-block quotient, the following numbers of **new distinct raw slots** are necessary. The mixed column also retains the original twenty-one small-prime slots at 2521.

| s | New slots, 274177 only | New slots, either prime |
|---:|---:|---:|
| 50 | 185 | 180 |
| 100 | 379 | 374 |
| 200 | 768 | 763 |
| 500 | 1,936 | 1,930 |
| 1,000 | 3,886 | 3,880 |

The corresponding [unweighted physical bounds](https://github.com/eliottcassidy2000/math/blob/fef96827f3facc4ea75b29e5cb03d854998348b2/research/fermat_phase_physical_cross_block_cut_ceiling.md) are (184,179), (378,373), (766,761), (1934,1929), (3884,3879). This strengthens the [nested cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) at high error budgets. The small-error witnesses and the exact packing near the maximum possible error budget are separate. These are lower bounds, not proposed repair banks or primality tests.

## Weighted physical gap capacities

For local j,k in {0,…,63}, give the pair weight w_g when its shorter circular distance is g and floor(j/4) differs from floor(k/4); otherwise zero. The 32 counts are 16,32,48, then 64 for gaps 4 through 31, and 32 at gap 32. Let W be their weighted total. Each pair must be separated at least 2s+1 times or the s-error Hamming balls intersect. If the retained slots pay B units, a repair of length m is impossible when the **sum of the m highest scores of unused slots** is less than W(2s+1)−B.

This refines the concurrent [lag-weight certificate](https://github.com/eliottcassidy2000/math/blob/6ebd1d124e07a91968dbb8053ca88e54b80935d2/research/fermat_phase_physical_multipartite_cut_gap_20261214.md). Use actual phase lag rather than just quotient gap: gap 14 is a critical full-bank lag, and different physical gaps can join the same pair of quotient blocks. The [raw-query symmetry](https://github.com/eliottcassidy2000/math/blob/f67ced0b38ac2df372be8e5623ecf72e5dde240c/research/fermat_raw_query_bank_time_dihedral_symmetries_20261214.md) reduces the large census to 17,136 nonzero orbits, because multiplying k by 256 rotates the phase by four. Still count every slot separately, and remove the retained slots after forming the histogram.

In the mixed bank, take the [fixed CRT witness](https://github.com/eliottcassidy2000/math/blob/fef96827f3facc4ea75b29e5cb03d854998348b2/research/fermat_phase_physical_cross_block_cut_ceiling.md) with small local index i_r=(440,145,406,255)_r for residue r. A 2521 column then reads a four-bit residue word. Sum the weights between each residue pair once, score the actual small columns, and merge the two histograms. With the first weights below, W=120,000, the maximum large-prime score is 61,800 and the maximum small-prime score is 60,352. The coefficient in the single-cap lower bound is **400/103 ≈ 3.8835** even allowing either prime. Only 32 unused large slots reach that cap, so the distinct-slot sums matter.

The three integer vectors are witnesses, not optimality claims. The last two were proposed by minimizing the sum of the largest charges at lengths 1934 and 3884, respectively. Only the exact integer census below is used in the proof.

## Replay

```js
function certify(weight){
 const p=274177,sq=new Uint8Array(p),seen=new Uint8Array(p);
 for(let i=0;i<p;i++)sq[i*i%p]=1;
 const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
 const small=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961], phases=[440,145,406,255], p1=2521;
 const sq1=new Uint8Array(p1);for(let x=0;x<p1;x++)sq1[x*x%p1]=1;
 const sqp=(a,n,p)=>{let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;};
 const cols=phases.map((i,r)=>{if(i%4!==r)throw Error("CRT");const n=i+8,a=sqp(2,sqp(2,n-1,1260),p1),C=sqp(2,2*n+3,p1),F=(a*a+1)%p1;
 return Array.from({length:p1},(_,k)=>{let x=(a+1+k*C)%p1;return sq1[(x*x-F+p1)%p1];});});
 const M=Array.from({length:4},()=>Array(4).fill(0));
 for(let g=1;g<=32;g++)for(let i=0;i<(g===32?32:64);i++){
  const j=(i+g)%64;if((i>>2)===(j>>2)||i%4===j%4)continue;
  M[i%4][j%4]+=weight[g-1];M[j%4][i%4]+=weight[g-1];
 }
 const h1=k=>M.reduce((s,m,a)=>s+m.reduce((z,v,b)=>z+(a<b&&cols[a][k]!==cols[b][k]?v:0),0),0);
 const nEdges=Array.from({length:32},(_,i)=>i<3?16*(i+1):i===31?32:64);
 const D=nEdges.reduce((a,b,i)=>a+b*weight[i],0);
 function col(k){
  let C=2**19%p,bits=[];
  for(let i=0;i<64;i++){const x=(2+C*k)%p;bits.push(sq[(x*x-2+p)%p]);C=C*4%p;}
  let charge=0;
  for(let g=1;g<=32;g++)for(let i=0;i<(g===32?32:64);i++){
   const j=(i+g)%64;if((i>>2)!==(j>>2)&&bits[i]!==bits[j])charge+=weight[g-1];
  }
  return charge;
 }
 const hist=new Int32Array(D+1);
 let old=0,max=0,orbits=0;
 for(let k=1;k<p;k++)if(!seen[k]){
  let j=k;for(let t=0;t<16;t++){if(seen[j])throw Error("orbit");seen[j]=1;j=j*256%p;}
  if(j!==k)throw Error("orbit length");
  const h=col(k);hist[h]+=16;max=Math.max(max,h);orbits++;
 }
 hist[0]++;
 for(const k of keep){const h=col(k);hist[h]--;old+=h;}
 const HH=hist.slice();let oldSmall=0,maxSmall=0;
 const used=new Set(small);
 for(let k=0;k<p1;k++){const h=h1(k);if(used.has(k))oldSmall+=h;
 else {HH[h]++;maxSmall=Math.max(maxSmall,h);}}
 function bound(s,mixed){
  let need=(2*s+1)*D-old-(mixed?oldSmall:0), h=mixed?Math.max(max,maxSmall):max,t=0; const H=mixed?HH:hist;
  const indiv=need>0?Math.ceil(need/max):0;
  while(need>0&&h>0){let x=Math.min(H[h],Math.ceil(need/h));t+=x;need-=x*h;h--;}
  return need>0?null:t;
 }
 return {D,old,oldSmall,max,maxSmall,orbits,ntop:hist[max],table:[25,50,100,200,500,1000,10000].map(s=>[s,bound(s,false),bound(s,true)])};
}
const A=[43,67,59,51,74,58,64,58,44,60,60,72,67,71,60,81,66,45,75,70,58,48,62,62,73,59,61,73,61,57,63,67], B=[79,90,91,89,98,87,96,75,101,89,92,110,97,109,108,101,102,85,114,100,75,77,95,86,112,88,83,100,81,97,87,96], C=[82,92,96,85,92,86,103,88,103,89,87,108,97,103,104,95,102,87,114,97,80,87,93,88,100,97,81,93,81,101,85,94];
const p=[A,B,C].map(certify);
const best=[1,2,3,4,5].map(j=>[p[0].table[j][0],
 Math.max(...p.map(q=>q.table[j][1])),Math.max(...p.map(q=>q.table[j][2]))]);
if(String(best)!=="50,185,180,100,379,374,200,768,763,500,1936,1930,1000,3886,3880"||
 p[0].D!==120000||p[0].max!==61800||p[0].maxSmall!==60352||p[0].ntop!==32||
 p.some(z=>z.orbits!==17136))throw Error("weighted witness");
console.log(best);
```

## Parity addendum

The [parity argument for low errors](https://github.com/eliottcassidy2000/math/commit/b196b8fa18c2b0488489ed068930c2e5d3d13091) also strengthens the weighted census. After **all** retained and added reads, give each of the 64 reply words its Hamming parity. Same-parity words have even distance, so their required distance is at least 2s+2, not 2s+1. A two-color cut on 64 sites cuts at most 1024 pairs even before excluding within-block pairs. Hence at least 1920−1024=896 cross-block pairs must pay one extra unit. Their total weight is at least the sum of the 896 smallest cross-block weights, with multiplicities. That gives credits of 49,536, 75,584 and 77,168 for the three vectors above. These are rigorous credits without solving a weighted max-cut or assuming a particular parity profile.

In the replay add `const parity=nEdges.flatMap((n,i)=>Array(n).fill(weight[i])).sort((a,b)=>a-b).slice(0,896).reduce((s,x)=>s+x,0);` after computing D. In `bound` replace `(2*s+1)*D-old` by `(2*s+1)*D+parity-old` and update the expected rows for the entrywise maxima:

| s | New at 274177 only | New at either prime |
|---:|---:|---:|
| 50 | 186 | 181 |
| 100 | 380 | 375 |
| 200 | 768 | 763 |
| 500 | 1,936 | 1,931 |
| 1,000 | 3,886 | 3,881 |

As before, these are necessary bounds, not constructions.
