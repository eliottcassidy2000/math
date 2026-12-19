# Three ports: recovering the shared register can hide a failed gluing test

## Original-source dependency

Original [M96269.w008455, lines 52–53](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M96269.lean#L52-L53) is [dim_sum, lines 58–59](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/D/DimensionTheoryOfMeasuredSystems.lean#L58-L59) in the pinned edition. Both rewrite the relative measure of a direct block sum against bottom into the sum of the two relative measures, then apply finiteness to pass through ENNReal.toReal_add. The adjacent dim_eq_map_add_ker is the source rank-nullity law, not an assertion that a triple assembled from pairwise inspections is jointly feasible. This continues the [two-port mark budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/af57e016e72aced69b79b299d523e509a4360e58/research/heraclitus-original-block-diagonal-mark-budget.md).

## Finite vector-space result

Let Q be a finite-dimensional vector space over any field. Three ports observe an underlying shared value through Q/U, Q/V, Q/W. Assume U,V,W are pairwise disjoint, meaning all their pairwise intersections are zero. Write u=dim U, v=dim V, w=dim W, and

    t = dim(W ∩ (U+V)) = u+v+w−dim(U+V+W).

In this model there are t independent compatibility conditions missed by **all** pairwise checks together. More precisely let P be the space of triples of cosets whose pairs have a common representative, and J the space of triples with a common representative all at once. Then P/J canonically identifies with U ∩ (V+W) after choosing port U first, and has dimension t. These identities are for vector-space quotient observations, not a descent theorem for arithmetic objects.

To see this, subtract a single global diagonal value so the first coset is U. Compatibility with the first coset permits unique representatives x,y∈U for the other two cosets because the intersections are zero. The remaining pair is compatible exactly when x−y∈V+W. Changing the chosen diagonal normalization adds the same element of U to both representatives; joint compatibility is exactly x=y. Every permitted x−y occurs, by taking y=0. This yields the claimed quotient.

## All budgets and the trade-off

After attaching marks, prescribe exact residual invisible dimensions α,β,γ for subspaces U'≤U,V'≤V,W'≤W. Each such choice is achievable by local linear marks (take the quotient by the desired residual kernel on the original kernel, then extend the marks). Put

    l₁=max(0,α−u+t), l₂=max(0,β−v+t), l₃=max(0,γ−w+t)
    lo=max(0,l₁+l₂+l₃−2t),    hi=min(t,α,β,γ).

The new pairwise-invisible defect t' can be **every integer from lo to hi, and no other**. The dimension lost from the quotient that is readable by all three ports is correspondingly α+β+γ−t'. Thus minimizing that loss prefers *more* hidden compatibility conditions, whereas making the pairwise tests conclusive prefers fewer. Those are different objectives.

Proof: let M be the kernel of the sum map U⊕V⊕W→Q, of dimension t. Each coordinate projection on M is injective because the other two summands are disjoint. Inside the three t-dimensional images of M, the residual intersections have dimensions b_i in [l_i,min(t,α_i)]. Every such subspace is possible by extending it in a complement. Pull the three choices back to M. The new kernel is their triple intersection, with lower bound lo and upper bound hi. For any desired k between those limits choose b_i=max(l_i,k). Then sum b_i≤2t+k: if any l_i<k this follows because the other two terms are at most t, and otherwise it is the lower-bound inequality. Fix a k-dimensional intersection and choose coordinate subspaces in the remaining t−k dimensions. Their complements can cover the remaining coordinates because the total of their complement sizes is at least t−k. This produces exactly dimension k.

Example: in Q=F₂³, let U=⟨e₁⟩, V=⟨e₂⟩ and W=⟨e₁+e₂⟩. The unusable pairwise-compatible triple is (U,V,e₁+W): the first two force zero and the last excludes it. The shared quotient readable at all ports still has dimension one. If W is replaced by ⟨e₃⟩, the local and pairwise ranks are unchanged, pairwise gluing becomes sufficient, and the shared quotient drops to dimension zero.

The replay enumerates all unordered pairwise-disjoint triples of binary subspaces of F₂⁴ and every exact residual budget, checking the full interval (105,181 cases). This is a new theorem in the finite vector model. The Lean comparison is textual at both pins, not a fresh build.

```js
const N=16, dim=A=>Math.log2(A.length);
const sum=(A,B)=>[...new Set(A.flatMap(a=>B.map(b=>a^b)))].sort((x,y)=>x-y);
const M=new Map([["0",[0]]]);for(const W of M.values())for(let x=1;x<N;x++)if(!W.includes(x)){const Y=sum(W,[0,x]);M.set(Y.join(),Y);}
const S=[...M.values()], bins=S.map(U=>{let z=Array.from({length:dim(U)+1},()=>[]);for(const A of S)if(A.every(x=>U.includes(x)))z[dim(A)].push(A);return z;});
const apart=(U,V)=>U.slice(1).every(x=>!V.includes(x));
const defect=(A,B,C)=>dim(A)+dim(B)+dim(C)-dim(sum(sum(A,B),C));
let count=0;
for(let i=0;i<S.length;i++)for(let j=0;j<=i;j++)if(apart(S[i],S[j]))for(let k=0;k<=j;k++)
if(apart(S[i],S[k])&&apart(S[j],S[k])){
 const t=defect(S[i],S[j],S[k]);
 for(let a=0;a<bins[i].length;a++)for(let b=0;b<bins[j].length;b++)for(let c=0;c<bins[k].length;c++){
  const seen=new Set();for(const A of bins[i][a])for(const B of bins[j][b])for(const C of bins[k][c])seen.add(defect(A,B,C));
  const l=[a,b,c].map((x,h)=>Math.max(0,x-dim(S[[i,j,k][h]])+t));
  const lo=Math.max(0,l[0]+l[1]+l[2]-2*t), hi=Math.min(a,b,c,t);
  if(seen.size!==hi-lo+1||[...seen].some(d=>d<lo||d>hi))throw Error("budget interval");count++;
 }
}
console.log(count);
```
