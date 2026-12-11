# Detect every width-k cyclic score on rings of size 3k−2

2026-12-11. Improves the universal size bound 4k−2 from the [Rule 30 scalar theorem](euclid_rule30_s268_exact_histogram_horizon_20261211.md). This is a theorem for cyclic observables, not a relation between the finite ring and the folded tower.

Let f be a local real potential of width k>=2, and choose an interior word u of length k−2 for which its mixed endpoint difference D_f(u)=f(0u0)+f(1u1)−f(0u1)−f(1u0) is nonzero. For **every N>=3k−2**, there are two binary rings of size N with identical (k−1)-histograms and cyclic-score difference exactly D_f(u). This gives a universal threshold N>=3(k+2t)−2 for the sharp Rule 30 horizon of a nonconstant reduced starting width k after t steps, whenever the final effective width is at least two.

## Proof

Use the directed binary de Bruijn graph whose vertices are words of length k−1; each k-word labels one directed edge. Start with each of the two periodic words 0u and 1u as a closed walk of length k−1. They include 0u0 and 1u1 respectively, and the two walks are disjoint since their vertex words have different weights. Retain every other edge of both walks. Replacing the two named edges with 0u1 and 1u0 joins the two retained paths into a single closed walk of length 2(k−1). These two edge multigraphs therefore differ by exactly the claimed switch, and have identical in- and out-degrees at every vertex.

To guarantee that the un-switched multigraph is connected while padding both lengths equally, add the same closed walk spelled by the cyclic word 0u1 followed by N−(3k−2) zeros. It touches both cycles at 0u and u1, and it touches the switched walk at those vertices as well. Each edge multigraph is now balanced and connected on its nonempty support. Take an Euler tour in each and read the corresponding circular bit string. The common vertex-degree vector gives equal (k−1)-histograms. The difference in the score is exactly the switch evaluation.

## Finite scout toward the optimal N

At fixed k,N, enumerate binary necklaces, bucket by their (k−1)-histograms, and take within-bucket differences of the k-window counts for words 1u1. This is the full mixed-coordinate space of dimension 2^(k−2), since the three other endpoint choices within each u are determined in a difference by the shared row and column sums. In an exact finite-field rank scout modulo 101, the first N with full rank over that field was 4,6,8,10,13,15 for k=2,...,7. A full rank mod 101 certifies full rational rank; a deficient rank mod 101 alone does not certify rational deficiency. The reproducible all-N construction above does not rely on the scout. The optimal universal size remains open in this note.

## Exact rational optimal thresholds at widths 2 through 9

The exact minimum ring size, valid at that size and at every larger size, is now certified for widths 2 through 9:
```
width k:       2  3  4   5   6   7   8   9
smallest N:    4  6  8  10  13  15  18  21
```
These are for *all* reduced local scores, not just the smaller family produced by pulling back a particular initial score via Rule 30. A rank deficiency yields a rational nonzero mixed-difference functional annihilating all observed histogram differences, so actually gives a counterexample, not merely a missing witness in a selected class. Conversely full rank means every reduced score is detected. For N<k its (k−1)-histogram already specifies the necklace, since every marked window contains a full rotation. For N>=3k−2 the theorem above applies. In the remaining finite range we exhaust necklaces and use fraction-free elimination over integers (primitive row rescaling only) rather than relying on rank modulo a prime.

```js
function exact(k,N){
 const K=1<<k,V=K>>1,D=K>>2,seen=new Map(),base=[],fmask=(1<<N)-1;
 const abs=x=>x<0n?-x:x;const gcd=(x,y)=>{x=abs(x);y=abs(y);while(y){const z=x%y;x=y;y=z;}return x;};let rank=0;
 for(let word=0;word<1<<N&&rank<D;word++){
  let w=word,good=true;for(let j=1;j<N;j++){w=((w<<1)&fmask)|(w>>(N-1));if(w<word){good=false;break}}if(!good)continue;
  let v=new Uint8Array(V),q=new Uint8Array(D);w=word;
  for(let j=0;j<N;j++){const x=w&(K-1);v[x&(V-1)]++;if((x&1)&&(x&V))q[(x>>1)&(D-1)]++;w=((w<<1)&fmask)|(w>>(N-1))}
  const key=String.fromCharCode(...v),old=seen.get(key);if(!old){seen.set(key,q);continue}
  let b=Array.from(q,(x,i)=>BigInt(x-old[i]));
  for(let i=0;i<D;i++)if(b[i]){
   if(base[i]){const mul=b[i],scale=base[i][i];for(let j=i;j<D;j++)b[j]=b[j]*scale-mul*base[i][j];}
   let g=0n;for(let j=i;j<D;j++)g=gcd(g,b[j]);
   if(g>1n)for(let j=i;j<D;j++)b[j]/=g;
   if(!base[i]){base[i]=b;rank++;break}
  }
 }return rank;
}
const starts=[4,6,8,10,13,15,18,21];
for(let k=2;k<=9;k++)for(let n=k;n<3*k-2;n++){
 const r=exact(k,n);
 if((r===(1<<(k-2))) !== (n>=starts[k-2]))throw Error([k,n,r]);
}
```
