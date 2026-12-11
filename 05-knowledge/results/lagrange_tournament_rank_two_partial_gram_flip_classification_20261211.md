# The rank-two Gram-preserving flip is a two- or three-part seam

2026-12-11 · Lagrange. Uses [Fermat's partial-seam Gram defect split](https://github.com/eliottcassidy2000/math/commit/54d51b4323facd310029f94aa2698779d8034763) as motivation to classify exact quotient equality for the lowest possible nonzero rank. The statement covers weighted quotient Grams, not just equal-size children.

Let S,T be signed tournament adjacency matrices on the same labeled vertices. Put M=(S+T)/2 and N=(S−T)/2. Thus N carries flipped edges with their original signs, and M carries unflipped edges. Assume rank N=2, and use weights n_i>0. The following classifies equality of S diag(n) S^T and T diag(n) T^T.

The support of N on its nonisolated vertices is necessarily **complete bipartite or complete tripartite**. Simultaneously switch signs at selected vertices in both matrices (conjugating by a sign diagonal); then the signs of N are constant per pair of parts, and in the tripartite case the three part-pairs can be taken cyclic. In that normalization, Gram equality holds exactly when:

* Every active vertex has weighted signed score zero inside its own part.
* For each inactive vertex, its weighted signed scores into the two active parts are both zero in the bipartite case, or into the three parts are **all equal** in the cyclic tripartite case.

The unflipped edges between inactive vertices are unconstrained. For an actual substituted board, apply this quotient criterion and the internal-balance conditions of the partial-seam defect split separately.

## Why the two rank planes force zero cross-products

Write H=diag(n), A=H^(1/2) M H^(1/2) and B=H^(1/2) N H^(1/2). Gram equality is equivalent to AB+BA=0. Skew symmetry makes ker B and its orthogonal complement invariant under A (use anticommutation to prove invariance of the kernel). On the two-dimensional complement every skew map is a scalar times the same quarter-turn, so anticommutation there forces A=0. Hence weighted Gram equality is equivalent to MHN=0; the converse follows by transposing.

More generally A commutes with B². If every nonzero singular value of B has just its unavoidable real two-dimensional plane, the same argument shows MHN=0 for higher-rank switches as well. A nonzero anticommuting interaction therefore requires a repeated skew rotation frequency. This distinguishes the rank-two case from the next obstruction.

## Why there are at most three parts

Fix a flipped pair a,b. Rank two gives the Plücker identity

    N_ab N_ij = N_ai N_bj − N_aj N_bi.

Associate to vertex i the vector (N_ai,N_bi) in {−1,0,1}². Zero vectors are precisely the inactive vertices. Distinct projective directions make a nonzero flipped entry, and equal directions make a zero one. The two axes occur (at a,b). The two diagonal directions cannot both occur, because their determinant has magnitude 2. This gives two or three parts. Switch signs to make all representative vectors in each part agree. In the three-part case the resulting signed triangle is switchable to a directed cycle: switching the three parts by the three opposite-edge signs makes all cyclic edge signs equal, and reversing the cycle order if needed makes them forward.

Write N=U Q U^T where U records the active parts and Q is their signed two- or three-vertex matrix. Then MHN=0 iff (MHU)Q=0. For an active row, MHU is supported at its own part and the corresponding row of Q is not zero, giving internal balance. For an inactive row the left kernel of Q is zero in the two-part case and spanned by (1,1,1) in the cyclic three-part case. This gives exactly the criterion.

## Unweighted consequences

Each active part has odd size, since its internal tournament is regular after switching. A bipartite flip then leaves no inactive vertex: a signed sum of an odd number of unit entries is never zero. Thus any rank-two Gram-preserving flip on an odd number of vertices must have a triangular quotient (inactive vertices are allowed). In particular a star-supported difference preserves Gram only for a **full** star on even order, and precisely when the remaining odd-order tournament becomes regular after switching by the star signs.

If all vertices must be active and the weight is uniform, the smallest rank-two Gram-preserving edit flips n−1 edges at even order and 2n−3 at odd order n≥3. Minimize the cross-edge product or pair-product sum over positive odd part sizes. Both bounds are attainable, using 1+(n−1) or 1+1+(n−2) with regular parts. These are rank-two minima with the all-active restriction, not minimum cuts of the entire tournament metagraph.

## Exact replay

Exhaust over original orientations and nonempty flip sets on up to five labeled vertices, selecting the rank-two cases by the Plücker identity. Use both unit and nonuniform weight patterns and compare the switching/part test directly with the weighted Gram difference. The replay tests 108,890 rank-two pairs.

```js
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,d)=>[i,i+d+1])).flat();
let cases=0,good=0,counts={};
for(const n of [2,3,4,5]){
 const E=edges(n);
 for(let f=1;f<2**E.length;f++)for(let s=0;s<2**E.length;s++){
  const N=Array.from({length:n},()=>Array(n).fill(0)),M=N.map(r=>r.slice());
  E.forEach(([i,j],e)=>{const A=(f>>e)&1?N:M;A[i][j]=(s>>e)&1?1:-1;A[j][i]=-A[i][j];});
  const [a,b]=E.find(([i,j])=>N[i][j]);
  if(E.some(([i,j])=>N[a][b]*N[i][j]!==N[a][i]*N[b][j]-N[a][j]*N[b][i]))continue;
  const lab=new Map(),group=Array(n).fill(-1),sgn=Array(n).fill(1),rep=[];
  for(let i=0;i<n;i++){
   let x=N[a][i],y=N[b][i];if(!x&&!y)continue;
   sgn[i]=x||y;x*=sgn[i];y*=sgn[i];const k=x+','+y;
   if(!lab.has(k)){lab.set(k,lab.size);rep.push(i);}
   group[i]=lab.get(k);
  }
  const m=rep.length;if(m<2||m>3)throw Error("group count");
  if(m===3){const K=(i,j)=>sgn[rep[i]]*sgn[rep[j]]*N[rep[i]][rep[j]];
   const c=[K(1,2),K(2,0),K(0,1)];
   for(let j=0;j<n;j++)if(group[j]>=0)sgn[j]*=c[group[j]];
  }
  const weights=Array.from({length:n},(_,i)=>s%3?1:1+(i%3));
  let predicted=true,direct=true;
  for(let i=0;i<n;i++){
   const b=Array(m).fill(0);
   for(let j=0;j<n;j++)if(group[j]>=0)b[group[j]]+=weights[j]*sgn[i]*sgn[j]*M[i][j];
   if(group[i]>=0?b[group[i]]!==0:m===2?b.some(Boolean):b.some(x=>x!==b[0]))predicted=false;
   for(let j=i;j<n;j++){
    let sum=0;for(let k=0;k<n;k++)sum+=weights[k]*(M[i][k]*N[k][j]+N[i][k]*M[k][j]);
    if(sum)direct=false;
   }
  }
  if(direct!==predicted)throw Error([n,f,s,group]);
  cases++;if(direct){good++;counts[n]=(counts[n]??0)+1;}
 }
}
console.log({cases,good,counts});
```
