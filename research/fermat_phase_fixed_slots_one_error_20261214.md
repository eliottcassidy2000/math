# Correct one bad Fermat phase reading using 33 fixed slots

**Exact finite result.** For the settled phase n modulo 20,160, a particular bank of 33 labeled raw slots, 22 at p=2521 and 11 at p=274177, has minimum Hamming distance exactly three. It corrects any one wrong reading or any two known erasures. Every fixed bank of raw slots from these two probes with that guarantee needs at least 21 slots: at least 13 from 2521 and at least eight from 274177. Optimality of 33 is not asserted. This is phase recovery, not primality or sieve coverage.

The [period proof](https://github.com/eliottcassidy2000/math/commit/4e7dcbeef27473d653aa21c3dbd45dedf2fb5b94) and its [atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/c180e0a8164f3beedadc1144ac09cbc6373d9e6a) distinguish a two-bit read, the period of a two-bit stream, and two full masks. The [full-bank distance 1211](https://github.com/eliottcassidy2000/math/commit/7d9b0a379e05561316b0bd2c5a5a0301cd48f39f) concerns all 276,698 labels. Here we puncture to a fixed small list and measure its remaining distance. The proof transfers the radius-one packing move from [Hamming (1950)](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x), but tests tightness using the actual quadratic slots, not a hypothetical linear code.

## Distance splits by the shared residue, not by independent phases

The two phase moduli are 1260 and 64 with gcd four. An overall phase is uniquely a pair of local phases agreeing mod 4. At each prime, form a symmetric 4-by-4 table D: off diagonal its (r,s) entry is the minimum local distance between words in classes r,s, while its diagonal entry minimizes over *distinct* phases in that class. Then the exact concatenated minimum is the least of:
- the two local diagonal tables, since a pair differing only at that prime can agree at the other;
- the sums D_small(r,s)+D_large(r,s) for r≠s, since both parts must change and the individual minimizing pairs can be glued by CRT with no further restriction.

Indeed, if the two overall phases have the same residue but both parts change, their distance is the sum of two nonnegative terms and cannot beat the diagonal minima. This reduction does not require all different local word pairs to be well separated. It is sufficient and necessary for the stated fixed bank.

The slots, with zero-based indices, are
```
2521: 1041 1464 2374 2255 1921 736 424 120 1242 713 79 294 453 53 661 1002 2131 1623 2312 2096 2513 961
274177: 18829 8235 196796 200375 37544 44316 180688 30115 221475 128266 214506
```
The diagonal minima are all three in both tables. The off-diagonal sums in order (01,02,03,12,13,23) are (3,4,4,3,3,4). For decoding, retain the unique residue-compatible phase whose word fits within the stated error and erasure bounds. At distance three such a phase is guaranteed when the bounds hold and there is a true phase.

## Why at least 21 slots are necessary

Fix a large-prime phase and vary the small prime over its 315 phases in the same residue class. This gives a binary length-k distance-three code. For k≤11 its disjoint radius-one balls exceed the ambient cube. For k=12, at least 158 codewords have one parity. If there are a of that parity, balls cover 12a+(315−a) words of the other parity: each chosen center contributes all 12 neighbors there, and each center of the other parity contributes itself. This is at least 2053, greater than 2048. So k≥13.

Now fix a small-prime phase. There are 16 compatible large-prime phases, so the radius-one packing bound first allows length seven. At seven every residue class would be a perfect packing. For a set C of 16 words in the 7-cube this gives 1_C * 1_B=1 with B={0,e_1,...,e_7}. A Walsh character on a nonempty coordinate subset of size t has ball sum 8−2t. In particular each selected slot must be balanced and each slot pair has intersection four in every class (t=1,2). Form a graph on all individually balanced slots at 274177, joining pairs with that exact intersection in each of the four classes. Exhaustive arithmetic gives 640 vertices, 7,232 edges and 1,664 triangles, but no 4-clique. Thus a seven-slot bank is impossible, even before testing the higher perfect-packing conditions.

## Exact replay

The search used to propose 33 slots is not used as evidence of optimality. The following independently checks the upper bank and exhausts the balanced compatibility graph for the lower bound. It uses the settled local phases indexed by n=8+i.

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function qbits(p,o,L){
 const out=Array.from({length:4},()=>new Uint32Array(p));
 const sq=new Uint8Array(p);for(let s=0;s<p;s++)sq[s*s%p]=1;
 for(let i=0;i<L;i++){const n=i+8,a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);const F=(a*a+1)%p;
  for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])out[i%4][k]|=1<<(i>>2);if((x+=C)>=p)x-=p;}
 }return out;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const M=qbits(274177,128,64);
const balanced=[];for(let k=0;k<274177;k++)if(M.every(c=>pop(c[k])===8))balanced.push(k);
let adj=balanced.map((k,i)=>balanced.slice(i+1).map((l,j)=>[l,j+i+1]).filter(([l,j])=>M.every(c=>pop(c[k]&c[l])===4)).map(([,j])=>j));
let best=[], nodes=0, histogram=[];
function go(chosen,live){
 nodes++;histogram[chosen.length]=(histogram[chosen.length]||0)+1;
 if(chosen.length>best.length)best=chosen;
 for(let z=0;z<live.length;z++){
 const i=live[z],L=new Set(adj[i]);
 go([...chosen,i],live.slice(z+1).filter(j=>L.has(j)));
 }
}
go([],adj.map((_,i)=>i));
const lower={balanced:balanced.length,edges:adj.reduce((s,l)=>s+l.length,0),best:best.map(i=>balanced[i]),histogram,nodes};
const small=[1041,1464,2374,2255,1921,736,424,120,1242,713,79,294,453,53,661,1002,2131,1623,2312,2096,2513,961], large=[18829,8235,196796,200375,37544,44316,180688,30115,221475,128266,214506];
function distances(p,o,L,slots){
 if(new Set(slots).size!==slots.length||slots.some(k=>k<0||k>=p))throw Error('slots');
 const sq=new Uint8Array(p);for(let s=0;s<p;s++)sq[s*s%p]=1;
 const W=Array.from({length:L},(_,i)=>{
  const n=i+8,a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p),F=(a*a+1)%p;
  return slots.reduce((z,k,j)=>{const x=(a+1+k*C)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);
 });
 const ds=Array.from({length:4},()=>Array(4).fill(99));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  let r=i%4,s=j%4;ds[r][s]=ds[s][r]=Math.min(ds[r][s],pop(W[i]^W[j]));
 }
 return ds;
}
const DS=distances(2521,1260,1260,small), DL=distances(274177,128,64,large);
const d=Math.min(...DS.flatMap((row,i)=>row.map((s,j)=>i===j?Math.min(s,DL[i][i]):s+DL[i][j])));
if(lower.balanced!==640||lower.edges!==7232||lower.best.length!==3||String(lower.histogram)!=='1,640,7232,1664'||d!==3)throw Error('replay');
console.log({lower,DS,DL,d});
```

A practical next test is the middle interval from 21 through 32: eliminate a slot set using the four local distance tables before checking the CRT sums. Higher-distance targets require new bounds, not an extrapolation from this one-error certificate.
