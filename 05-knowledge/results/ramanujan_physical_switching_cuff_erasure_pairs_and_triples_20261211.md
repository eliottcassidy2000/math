# Physical edge cuffs after tournament switching: exact pair and triple erasures

**Proved.** Let G=K_n, n≥5, with vertices and physical edges marked. Put `Q=F_2^E/cuts(G)`. A physical r-cuff is the span in Q of the images of a set of r distinct marked edges; we start from the bank of all such sets. Use the [binary many-cuff criterion](fermat_binary_pants_plucker_bank_and_smith_ceiling_20261211.md): the remaining tests reproduce every abstract rank-r seam test exactly when their Plücker vectors span `Lambda^r Q`. Here the entire physical bank spans, since edge images generate Q. Marked physical cuffs are not ordinary A000568 classes; no quotient by vertex relabelings is taken.

- **Pairs:** any seven erasures are harmless, and eight can fail. The minimal failing sets are exactly the eight detectable pairs supported on a copy of K4 minus one edge. There are `6 binom(n,4)` such sets.
- **Triples:** any fifteen marked erasures are harmless, and sixteen can fail. The minimal failing sets are the sixteen detectable triples supported on a K4. There are `binom(n,4)` such sets. For n≥6 different marked triples already have different spans in Q.
- **K5 with equal triple spans deduplicated:** the 120 physical tests reduce to 105 abstractly distinct cuffs *from this physical bank*. Now thirteen erasures are harmless and fourteen can fail, with precisely ten minimal failing sets. They are supported on the union of two full stars. This differs both from the marked answer sixteen and from testing *all* abstract 3-planes of Q.

## Small supports force the first two distances

For a nonzero alternating r-form ω on Q let W(ω) be the number of physical r-edge sets on which it takes value one. Erasing a bank destroys its span iff some such ω vanishes on every retained item. The first failure size is therefore the minimum W. At minimum only one nonzero top-degree detector can disappear: over F2 any other nonzero detector supported on that same erased set would have the identical support and thus the identical full evaluation vector.

Call a physical edge active if insertion in ω is nonzero, and let S be the graph of its active edges, with m edges. The form factors through the switching quotient of S: extending by zero off S makes it vanish on the restrictions of every cut of G, and those restrictions are exactly the cuts of S. So the cycle rank of S is at least r. For pairs this needs m≥5, with equality only for K4 minus an edge; for triples m≥6, with equality only for K4. For example a connected simple graph of cycle rank r and v vertices needs v−1+r edges; cycle ranks two and three both need at least four vertices. Splitting off a second cyclic component cannot improve either minimum, since even one separate cycle costs three edges.

For r=2, every nonzero contraction by one active edge is a cut-annihilating 1-form and hence a cycle in S, with weight at least three. Counting each detected pair twice gives `W>=ceil(3m/2)`. Thus m≥6 gives at least nine, and m=5 can attain eight. For r=3, every contraction by an active edge is a nonzero 2-form, with weight at least eight by the pair result. Counting each detected triple three times gives `W>=ceil(8m/3)`. Here m≥7 gives at least nineteen, and m=6 attains sixteen.

To see attainment and uniqueness per support, when S has cycle rank exactly r its switching quotient has dimension r and thus only one nonzero alternating top form. An r-subset of edges is a basis modulo cuts iff deleting it leaves S connected: a dependency is a nonempty cut supported on that subset. Its complement then has v−1 edges and is a spanning tree. K4 has 16 trees and exactly 8 avoid a given edge (edge symmetry gives the same incidence count in its 16 trees). This recovers both weights and classifications. The witness support can be read back as the union of the erased physical sets. A duplicate span among r-subsets would give a cut dependency among at most r+1 edges. In K_n the shortest nonzero cut has size n−1, which excludes duplicates for r=2,n≥5 and for r=3,n≥6.

## The exact five-vertex deduplication correction

On K5 all four edges of a star form a cut. These are the only cuts of size four; nonstar cuts have size at least six. Each of the five stars identifies its four triples as one plane, and a triple belongs to at most one such star. Every other triple span is unique. Let ν count stars whose common triple value is one. Deduplication changes an evaluation weight W to W−3ν. Such a star must have all four of its edges active.

- With m=6 the support is K4, no full star is active, and the weight is 16.
- With m=7 and ν≤1, the weight is at least 19−3=16. With ν=2, the support is exactly the union of the two stars, a graph K2,3 plus the edge joining its two degree-four vertices. Its cycle rank is three. The 20 trees consist of 8 using the center edge (each leaf picks one endpoint), and 12 not using it (one leaf bridges the centers, and the other two each pick one endpoint). Hence the deduplicated weight is 20−6=14.
- With m=8, at most two stars are active; with m=9 at most three. The bounds are respectively `ceil(64/3)−6=16` and `24−9=15`.
- With m=10 and ν≤4 the bound is `ceil(80/3)−12=15`. If all five stars are active, for each edge e its contraction is nonzero on all three pairs of each of two disjoint triples (the other edges at its two endpoints). That contraction therefore has at least six active edges and weight at least nine. Summing over e gives W≥30 and the deduplicated weight is at least 15.

The ten choices of two star centers have distinct deleted sets: the evaluation code is injective (all physical evaluations are recovered by expanding duplicated entries, and physical wedges span). This proves all claims without relying on the small-dimensional census.

## What transfers from the archives

[Nogin, Theorem 2 and Proposition 3](https://www.researchgate.net/profile/Dmitrii-Nogin-2/publication/245681409_Codes_associated_to_Grassmannians/links/00b7d53c7b444ea3fc000000/Codes-associated-to-Grassmannians.pdf#page=4) identifies the distance of the **full** Grassmann evaluation code by counting the nonzero wedges of an alternating form and inducting by contraction. That abstract full-bank distance here would be `2^(r(dim Q−r))`. The physical restriction is a puncture to cographic columns, with constant-size bad cuts of the test bank already for r=2,3. The contraction argument above needs the cycle-space sparsity in place of counting all lines. The [March S209 parent-profile archive](https://github.com/eliottcassidy2000/math/commit/fec6827ee319f0af8cc78a874f874a70da780dcc) separates physical reversal multiplicities from identified image tests; the K5 correction is a concrete case where collapsing identical tests changes the fault budget. No parent-profile completeness is assumed. The nearby [Frankl coverage graph](https://github.com/eliottcassidy2000/math/commit/48d97ead357d7c5847bc06656d84870d66ccd43b) is a distinct use of small active graph supports and is not implied by these cycle-rank bounds. This is a finite switching/seam theorem, not an analytic height result.

## Replay

Gray-code run through all 2^15−1 alternating pair forms and all 2^20−1 triple forms on the six-dimensional K5 quotient; the latter run uses both marked and deduplicated evaluation columns. The output records (r, dedup, bank size, minimum weight, number of minima) and the support type.

```js
const choose=(n,k,a=[],x=0)=>k===0?[a]:Array.from({length:n-x-k+1},(_,i)=>x+i).flatMap(i=>choose(n,k-1,[...a,i],i+1));
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function n5(r,dedup){
 const n=5, Q=choose(n-1,2), E=choose(n,2);
 const M=E.map(([i,j])=>j<n-1?1<<Q.findIndex(([u,v])=>u===i&&v===j):Q.reduce((s,[u,v],k)=>s+((u===i||v===i)?1<<k:0),0));
 const D=choose(Q.length,r);
 function wedge(a){
  let z=0;
  for(let i=0;i<D.length;i++){
   const v=a.map(t=>D[i].reduce((s,j,k)=>s+((M[t]>>j&1)<<k),0));
   const S=[0];for(const x of v)if(!S.includes(x)){const l=S.length;for(let j=0;j<l;j++)S.push(S[j]^x)}
   if(S.length===1<<r)z|=1<<i
  }
  return z
 }
 let p=choose(E.length,r).map(wedge).filter(Boolean);if(dedup)p=[...new Set(p)];
 let cols=Array.from({length:D.length},(_,j)=>p.reduce((s,c,i)=>{if(c>>j&1)s[i>>5]|=1<<(i&31);return s},new Uint32Array(Math.ceil(p.length/32))));
 let state=new Uint32Array(cols[0].length), min=Infinity,cnt=0,gs=[];
 for(let i=1;i<1<<D.length;i++){
  const step=31-Math.clz32(i&-i), v=cols[step];
  let w=0;for(let j=0;j<state.length;j++){state[j]^=v[j];w+=pop(state[j])}
  if(w<min){min=w;cnt=0;gs=[]}if(w===min){cnt++;gs.push(i^(i>>1))}
 }
 let types={};
for(const g of gs){const ts=choose(E.length,r).filter(a=>pop(g&wedge(a))%2);let m=new Set(ts.flat()).size; const v=[m,ts.length,(ts.length-min)/3].join();types[v]=(types[v]??0)+1;}
return [r,dedup,p.length,min,cnt,types];
}
console.log([n5(2,false),n5(3,false),n5(3,true)]);
```
