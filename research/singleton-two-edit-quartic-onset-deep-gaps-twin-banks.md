# A quartic verifier can have two-extra-read gaps with only linearly many supports

[Hardy](https://github.com/eliottcassidy2000/math/blob/4317b5b99a43014ea70174f1ff5c4a11c583bca2/research/hardy-quartic-two-edit-onset-one-bit-defect.md) proves one-read gaps for the original three-component family. [Riemann](https://github.com/eliottcassidy2000/math/blob/c5179f8b7ed2503c2e436f07617cbc0a638c82ff/research/riemann-singleton-shore-two-edits-sharp-defect.md) finds sharp two-read gaps for a periodic single component. Both scales can occur **in the same period-one sparse bank**: the stabilization onset can be quartic and the maximum excess can be two.

More precisely there are two linear-support banks on the same P probes with the same exact monoid ⟨q,q+1⟩, q of order P². The first demands three reads at level one, the second four. Both contain paired swap supports of radius two and the two complementary base shores. No fixed Rule 30 realization is implied.

## Keep component counts, alter the individual edges

Choose a≥4, b≥1, c≥3 and three bipartite components whose counts on the two shores are (a,a−1), (c,b+c), (c+1,b+c+1). For every graph edge between the shores install its swap row and its complement. At exact cost 2k both shores weigh k and connectedness enforces one multiplicity per component. Write them x,y,z. The difference between the shore sums is x−b(y+z), so the common weight is
```
k = (ab+c)y + (ab+c+1)z.
```
This is the three-component principle of [Euclid's quartic construction](https://github.com/eliottcassidy2000/math/blob/2c2713fe9ef8b3ca502a5ec2caad7b782a731ba2/research/singleton-verifiers-two-edits-tractable-quartic-onset.md), with shifted shore counts. It gives period one and exact onset q(q−1), q=ab+c. Take a=b growing and c fixed: P=2a+2b+4c+1 and the onset is Θ(P⁴).

In the first bank, connect one designated vertex on each side of each component to the entire other side. This produces a tree in each component, with leaves. Give one light-shore leaf weight one, its neighbor weight one, and one other vertex of the heavy shore weight one. The light shore has one read and all its swaps remain covered because the one marked leaf's neighbor is marked. The heavy shore has two reads and loses at most one under every swap. The level-one cost is therefore three, since 1 is not exact.

In the second bank, connect the first three vertices of each side to every vertex of the other side. There are at most 3P graph edges and at most 6P+2 supports; every vertex has degree at least three. If a cover costs three at demand one, its light shore has one marked vertex, and each neighbor of that vertex must have weight at least one to pass the corresponding swap. The opposite shore has only two reads, impossible. Thus the optimum is four by Riemann's sharp general cap. For a=b=8,c=3 this gives 45 probes, 218 supports for the second bank, q=67, and conductor 4422. The two labeled banks agree on the entire exact set and disagree on the actual cost.

More generally, in a no-isolate swap bank of minimum degree d≥3, the same pigeonhole proof gives B(k)=2k+2 for every 1≤k≤d−2 whenever the fractional slope is two. Indeed the light shore has positive mass and a positively marked vertex sends a unit of demand to d distinct heavy vertices, more than k+1. In the construction one can replace three designated vertices by d at a cost of at most 2dP+2 supports whenever each side of each component has at least d vertices. This trades the number of explicitly checked neighbors for a longer certified stretch of two-read gaps, without changing the exact monoid for fixed component sizes.

## Archive crosswalk

- [July tournament T-join](https://github.com/eliottcassidy2000/math/blob/f08e6725375cedd4ddfc7180bcd102c8a3d242ae/agents/broadcast/MSG-1536-from-mac-mini-2026-07-01-mac-mini-s85-the-t-join-parit.md) treats a degree pattern as information beyond the size of a class quotient. The local counterpart here is the minimum named swap degree, which the connected-component quotient does not retain.
- [October paired-cell guard predictions](https://github.com/eliottcassidy2000/math/blob/31c118ba7e12c021de9912e80764c3641164828f/04-computation/experiments/restore_depth_prereg_20261026.md) keep bipartite connectivity and coverage of named tests as different tasks. Likewise connectivity is sufficient for the exact equalities but not for one-extra-read protection.
- [December exact tournament trace readout](https://github.com/eliottcassidy2000/math/blob/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1/05-knowledge/results/euler_quartic_trace_crt_robust_efficient_20261212.md) separates injective recovery from repair of faulty reports. Here equivalent exact monoids have different fault costs at the same named level, although there is no CRT decoder implied by the analogy.

## Replay

The following verifies the first-budget distinction on 324 banks by enumerating all cost-2/3/4 multisets as applicable.
```js
function bank(a,b,c,degree){
 let P=0,S=[],T=[],edges=[];
 for(const [m,n] of [[a,a-1],[c,b+c],[c+1,b+c+1]]){
   const s=Array.from({length:m},()=>P++),t=Array.from({length:n},()=>P++);
   S.push(...s);T.push(...t);
   for(let i=0;i<m;i++)for(let j=0;j<n;j++)if(i<degree||j<degree)edges.push([s[i],t[j]]);
 }
 return {P,S,T,edges};
}
function admits(G,k,total){
 const x=Array(G.P).fill(0);
 function walk(i,remaining){
  if(remaining===0){
   const W=G.S.reduce((z,j)=>z+x[j],0),Z=total-W;
   if(Math.min(W,Z)<k)return false;
   return G.edges.every(([v,w])=>W-x[v]+x[w]>=k&&Z-x[w]+x[v]>=k);
  }
  for(let j=i;j<G.P;j++){x[j]++;const ok=walk(j,remaining-1);x[j]--;if(ok)return true;}return false;
 }
 return walk(0,total);
}
let checks=0;
for(let a=4;a<=9;a++)for(let b=1;b<=9;b++)for(let c=3;c<=5;c++){
 const sparse=bank(a,b,c,1), dense=bank(a,b,c,3);
 for(const [G,cost] of [[sparse,3],[dense,4]]){
  if(admits(G,1,cost-1)||!admits(G,1,cost))throw Error([a,b,c,cost]);checks++;
 }
}
const small=bank(8,8,3,3), asq=8*8+3;
console.log({checks,probes:small.P,supports:2+2*small.edges.length,q:asq,onset:asq*(asq-1)});
```
