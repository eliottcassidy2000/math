# Sharp corruption budgets for binary compression of two Pell reads

In the [two reflected read models](https://github.com/eliottcassidy2000/math/blob/71da48626870ebb9898dd7c3dd52b38c6024b887/research/collatz-pell-one-bit-repair-of-two-reflected-37643-relays.md), suppose the full first address is trusted and the second device returns a **fixed packet of bits that depend only on its own raw address**. Allow t wrong bits and s flagged erasures in that packet. Write d=2t+s+1. This does not assume a noisy first address, shifted reads, or adaptive predicates depending on the first address.

| Model | Exact packet length | With one wrong bit |
|---|---:|---:|
| 225859 / 752861, fine digit only | d | 3 |
| 225859 / 752861, fine digit and branch | ceil(3d/2) | 5 |
| 199 / 601, fine digit and branch | ceil(25d/24) | 4 |

## Reduction to distance on the ambiguity graph

Vertices are second-address symbols, with an edge whenever two different admissible targets can have those second symbols at the same first address. An encoder assigns a binary word to each vertex. Exact decoding under the stated faults requires Hamming distance at least d on every edge. Sufficiency follows by disjoint error balls on the unerased positions for the given trusted first address. Necessity follows because for distance at most 2t+s one can erase up to s differences and split the remaining discrepancies between two possible targets.

**Path, digit only.** The noiseless repair already projects the second address to the path vertex, and any nontrivial first-address fiber gives an edge. Repeat the two-color label d times. An edge gives the matching lower bound.

**Path with branch.** The second address also determines branch parity. Color by the pair of path parity and branch parity, so that every ambiguous pair has different colors. On the blind cell there are first addresses with both digit options on both branches, giving four actual targets behind one trusted first address; therefore one needs four binary words at mutual distance at least d. Each bit separates at most four of the six pairs, hence 4N≥6d. For equality use the three 2-by-2 partitions of the four colors, repeating them as evenly as possible. Each pair differs in exactly two of the three partition bits; the minimum distance is floor(2N/3). This attains N=ceil(3d/2).

**Odd cycle, digit and branch.** The 199/601 ambiguity graph is the 25-cycle in the existing physical readout. More generally let its length be any odd L. A binary coordinate can change on at most L−1 edges because the number of changes around a cycle is even. Summing the edge distances yields N(L−1)≥Ld. For the matching construction, every bit alternates around the cycle except on one edge where it stays constant. Choose those missed edges in round-robin order. Every edge then has distance at least N−ceil(N/L)=floor((L−1)N/L). This gives exactly N=ceil(Ld/(L−1)). At t=1 and s=0, for example, four bits each miss a different edge; every edge has distance 3 or 4.

This also upgrades the [composite reflection obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/81f5e0a5d63d5b61dd44bd5d2f56e97ca3905a1b/abstract-concepts/two-reflections-compressed-repair-odd-cycle-obstruction.md): for a disjoint union of paths and odd cycles the shortest odd cycle dictates the binary packet length (or d if there are no odd cycles). It is a fixed encoder on one device, distinct from the [multiple shifted report budget](https://github.com/eliottcassidy2000/math/blob/17bc6a7b0c2197c36af58fbe0b1df8ba4c7ecd7a/research/collatz-folded-pell-reads-sharp-adversarial-error-and-erasure-budget.md). Repeated coordinates represent separately corruptible transmissions, not repeated physical Pell measurements.

## Small replay

```js
function verify(L,d){
 const N=Math.ceil(L*d/(L-1));
 const dist=Array(L).fill(0);
 for(let k=0;k<N;k++){
  const z=[0];
  for(let e=0;e<L-1;e++)z.push(z[e]^(e!==k%L));
  for(let e=0;e<L;e++)dist[e]+=z[e]!==z[(e+1)%L];
 }
 if(Math.min(...dist)<d||(N-1)*(L-1)>=L*d)throw Error("cycle");
}
for(const L of [3,5,25,27,125])for(let d=1;d<=80;d++)verify(L,d);
for(let d=1;d<=80;d++){
 const N=Math.ceil(3*d/2), a=[0,1,2,3].map(c =>
   Array.from({length:N},(_,i)=>[c&1,c>>1,(c&1)^(c>>1)][i%3]));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
  if(a[i].filter((x,k)=>x!==a[j][k]).length<d)throw Error("four colors");
 if(4*(N-1)>=6*d)throw Error("lower bound");
}
```
