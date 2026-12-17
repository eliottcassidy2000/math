# A neighborhood stability bound at every coordinate rank

The [sharp endpoint count and equality classification](https://github.com/eliottcassidy2000/math/blob/149e8f7527880a1c12746d170ec135a5e26474e4/research/ramanujan-gilbreath-pascal-cover-sharp-sparsity-budget.md) identify the balanced blocks at zero excess. There is a weighted stability statement at **every** rank and over every field. It complements the [stronger linear-defect result in the singleton/digon regime](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/research/gilbreath-pascal-coordinate-sparsity-linear-defect-stability.md), rather than improving that special case.

Let m be matching size, r>0 rank, q=floor(m/r), and pick a matched m-by-m minor with nonzero diagonal. In its off-diagonal support draw i→j for a nonzero. Let w_i be the row support sizes including the diagonal. Let Δ be the total excess over the sharp budget and let

    δ = r − Σ_i 1/w_i.

A local defect is either a one-way pair or an induced three-vertex path with both edges bidirected. For any vertex-disjoint packing of local defects, let N_S count the vertices of S and all its undirected neighbors. Then

    Σ_{pairs S} 1/[N_S(N_S−1)]
      + Σ_{paths S} 4/[N_S(N_S−1)(N_S−2)]
      ≤ δ ≤ Δ/[q(q+1)].

Thus if the maximum off-diagonal undirected degree is D≥1, deleting at most

    floor(6 binom(3(D+1),3) Δ/[q(q+1)])

of the matched positions makes the remaining support a disjoint union of complete square blocks (or simply delete all m if cheaper). This does not assert each remaining block still has rank one. Entries outside the chosen matched submatrix consume part of Δ and may be charged separately. No actual-prime route is asserted.

## Simultaneous local improvement of the order

As in the sharp proof, take a uniform order of the matched positions and select i if it precedes every off-diagonal out-neighbor. The count Z is at most r because the selected submatrix is triangular, and E Z=Σ 1/w_i.

A witness S is active if every vertex of S comes before every neighbor outside S. This has probability 1/binom(N_S,|S|). When active, its members can be permuted in their own slots without changing any outside selection: all outside vertices adjacent to S lie after all of S. No two active groups in our disjoint packing can be adjacent, since then each would have to precede a vertex of the other. Therefore optimize the relative order of every active witness simultaneously. Within an active asymmetric pair the counts are 1 and 2 equally often. In a bidirected path only the two orders with the center last give two; the others give one. Thus the expected improvements conditional on activation are 1/2 and 2/3, respectively. Their sum cannot exceed r−E Z. This yields the weighted inequality.

For the defect count, each activation probability is at least 1/binom(3(D+1),3), and each mean gain at least 1/2. Take a maximal disjoint packing and delete its vertices. The remaining directed support is symmetric and its undirected graph has no induced three-vertex path, hence consists of cliques. This is a stability result for the directed matched support, not the acyclic bipartite mixed carry from the [structural atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md).

Finally the reciprocal proof gives a useful decomposition, where Δ_in is the excess counted *inside* the matched submatrix:

    Δ_in = q(q+1)δ + Σ_i (w_i−q)(w_i−q−1)/w_i.

Every term in the latter sum is nonnegative, directly pricing rows outside the balanced sizes q and q+1. In particular if rows have at most D+1 entries, each such outlier alone consumes at least 2/(D+1) of this inside budget.

## Replay

Checks all 4,165 directed supports through four matched positions, including simultaneous order changes on every permutation.

```js
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(z=>[v,...z])):[[]];
let checks=0;
for(let n=1;n<=4;n++){
 const U=Array.from({length:n},(_,i)=>i), P=perm(U), E=U.flatMap(i=>U.filter(j=>i!==j).map(j=>[i,j]));
 for(let m=0;m<2**E.length;m++){
  const r=U.map(i=>1<<i);E.forEach(([i,j],t)=>{if(m>>t&1)r[i]|=1<<j;});
  const arc=(i,j)=>Boolean(r[i]>>j&1), near=(i,j)=>arc(i,j)||arc(j,i);
  const pack=[],used=new Set;
  function add(S){if(S.every(x=>!used.has(x))){pack.push(S);S.forEach(x=>used.add(x));}}
  for(let i of U)for(let j of U)if(i<j&&arc(i,j)!==arc(j,i))add([i,j]);
  for(let i of U)for(let j of U)for(let k of U)if(i<j&&j<k){
   const T=[[i,j],[i,k],[j,k]];
   if(T.every(([x,y])=>arc(x,y)===arc(y,x))&&T.filter(([x,y])=>arc(x,y)).length===2)add([i,j,k]);
  }
  const count=p=>{let seen=0,n=0;for(let x of p){if(!(r[x]&seen))n++;seen|=1<<x;}return n;};
  let tot=0,mx=0,pred=0;
  for(let S of pack){
   const N=U.filter(x=>S.some(y=>near(x,y))).length;
   pred+=S.length===2?1/(N*(N-1)):4/(N*(N-1)*(N-2));
  }
  for(let p of P){tot+=count(p);mx=Math.max(mx,count(p));let q=p.slice(),g=0;
   for(let S of pack){
    const at=p.flatMap((x,i)=>S.includes(x)?[i]:[]);
    if(p.slice(0,at.at(-1)).some(x=>!S.includes(x)&&S.some(y=>near(x,y))))continue;
    g+=2-count(at.map(i=>p[i]));let best=q;
    for(let v of perm(S)){let y=q.slice();at.forEach((t,j)=>y[t]=v[j]);if(count(y)>count(best))best=y;}
    q=best;
   }
   if(count(q)!==count(p)+g)throw Error("swap additivity");
  }
  if(pred>mx-tot/P.length+1e-9)throw Error("budget");
  checks++;
 }
}
if(checks!==4165)throw Error(checks);
```
