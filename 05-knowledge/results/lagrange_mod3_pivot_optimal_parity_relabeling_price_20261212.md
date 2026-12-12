# Exact fixed parity repair for the mod-3 pivot, and its relabeling price

We use [Heraclitus's classification of ambiguous mod-3 pivots](https://github.com/eliottcassidy2000/math/blob/b6c08be5c659e2a5fd712ba25d6839060093c9b9/05-knowledge/results/heraclitus_weighted_tournament_pivot_mod3_lift_20261212.md): two distinct integral outputs over a residue board differ by reversing the signs on a single nonempty complete bipartite rectangle A×B of disjoint port sets. Every such rectangle is realizable: take the zero-edge graph to be just that complete bipartite graph, all its outside ports isolated, and all nonzero edges across the required bipartition oriented uniformly in the bipartition-normalized convention. Equivalently use the residue normal form in that classification. A parity bank repairs the *integral weighted board*, not any remaining ambiguity about its original rooted input. This answers the n−1 vs n gap left by [Weil's parity bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797042649903459).

## The exact number is n−1

Write the integral negative-sign bits in a fixed port order as an element of F₂^E, with E=binom(n,2). A linear bank is a collection of edge labels h_ij in its output vector space, and it reads the sum of the labels of negative edges. It repairs all residue boards exactly when no nonempty rectangle sums to zero.

Take a binary basis u_1,…,u_(n−1) of F_(2^(n−1)) and set u_n=u_1+⋯+u_(n−1). The only nonempty subset of the n labels with zero sum is the full set. Label an edge by
```
h_ij = u_i u_j .
```
For disjoint nonempty A and B the syndrome of their rectangle is exactly
```
(Σ_{i∈A} u_i)(Σ_{j∈B} u_j),
```
which cannot vanish since neither side is the full set. This costs n−1 binary reads. For the lower bound fix a port. Every nonempty subset of its incident edges is a rectangle, so its n−1 labels must be independent. This includes n=2.

The added port with label equal to the basis sum is essential to the shortcut: it makes each proper subset nonzero without needing the asymmetric factor (x+y) of a polynomial wedge. Even a full bipartition, where x=y, now gives its nonzero square.

## Relabeling exactness costs almost every bit

If the *same* linear bank must be equivariant under arbitrary port relabeling, the sharp number jumps to E−1 for n≥3, and is one for n=2. Equivariance means that a relabeling acts by an invertible transformation of the syndrome (affine is allowed to handle the reference orientation). Equivalently the bank's linear kernel K is invariant under permutation of its edge coordinates. The receiver can then transport the syndrome without having to recompute it from the integral board.

Let x∈K and let τ swap two ports i,j. Then x+τx∈K. On edges it is exactly the rectangle {i,j}×B, with B the ports adjacent to exactly one of i,j in the edge set x. The edge ij and all edges outside these two stars cancel. If B were nonempty it would be a forbidden rectangle in the kernel. So x is invariant under every transposition, hence constant on all edges. The only possible nonzero element of K is therefore the all-edge vector. For n≥3 the complete graph contains a triangle and is not a rectangle, so quotienting by this one-dimensional invariant space attains E−1. For n=2 its one edge is itself a rectangle, so nothing can be discarded.

This is a finite marked-comparison obstruction rather than an arithmetic descent theorem: fixing a frame costs n−1 binary reads, but a single bank compatible with every change of frame can save only one bit from the full edge list.

## Replay

Checks all 84,490 ordered disjoint nonempty pairs through n=10 and 502,170 graph/transposition differences through n=6.

```js
const poly=[0,3,7,11,19,37,67,131,283,529]; // degrees 1..9
const check=(x)=>{if(!x)throw Error("failed");};
function mul(a,b,d){
  let v=0;
  while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a>>d)a^=poly[d];}return v;
}
let rectangles=0, differences=0;
for(let n=2;n<=10;n++){
  const d=n-1,u=Array.from({length:n},(_,i)=>i<d?1<<i:(1<<d)-1);
  const mask=(1<<n)-1;
  for(let A=1;A<mask;A++)for(let B=mask^A;B;B=(B-1)&(mask^A)){
    let x=0,y=0,z=0;
    for(let i=0;i<n;i++)if(A>>i&1){x^=u[i];for(let j=0;j<n;j++)if(B>>j&1)z^=mul(u[i],u[j],d);}
    for(let j=0;j<n;j++)if(B>>j&1)y^=u[j];
    check(z!==0&&z===mul(x,y,d));rectangles++;
  }
}
for(let n=2;n<=6;n++){
  let E=[], map={};for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)map[i*n+j]=E.push([i,j])-1;
  const at=(x,y)=>map[Math.min(x,y)*n+Math.max(x,y)];
  for(let X=0;X<1<<E.length;X++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    const sw=x=>x===i?j:x===j?i:x;
    let diff=0;
    E.forEach(([a,b],k)=>{if(X>>k&1)diff^=(1<<k)^(1<<at(sw(a),sw(b)));});
    for(let k=0;k<n;k++)if(k!==i&&k!==j)check((diff>>at(i,k)&1)===(diff>>at(j,k)&1));
    E.forEach(([a,b],k)=>{if((a===i||a===j)===(b===i||b===j))check(!(diff>>k&1));});
    differences++;
  }
}
console.log(rectangles,differences);
```
