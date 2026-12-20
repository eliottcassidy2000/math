# Lucas powers of two-monomial operators give interval incidence graphs

The [two-overlapping-monomial computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/db9842d4edc921a9227303bb1df874ad831146b7/research/gauss-witt-two-overlapping-monomial-ranks.md) treats the first power of a local represented operator. Here powers **k=p^h−1** in characteristic p have a different exact decoder: a disjoint union of elementary interval graphs. It deals with arbitrary positive weights and finite caps on named variables. It is not a global descent statement and not the full Jordan form.

## Reduction and graph formula

Let the local model be the truncated polynomial ring with caps Z_i^{P_i}=0 and strict positive-weight cutoff N. Write the operator as multiplication by M+M', with nonzero coefficients absorbed in the notation. Factor out the monomial gcd D, and write the remaining monomials U,V on disjoint supports. For power k, strip D^k by subtracting k times its exponent from each affected cap and k·w(D) from the cutoff. A nonpositive cap in the reduced problem makes the rank zero. The reduction is exact because multiplying by D^k embeds the reduced monomial basis as the D^k-divisible outputs. Combine identical terms separately; if one residual monomial is constant, the residual operator is a unit.

As in the first-power proof, decompose the two disjoint supports into monomial chains, fixing the base of each chain and the unused exponents. Each block is K[X,Y]/(X^a,Y^b), with positive step weights u,v and strict cutoff L. Nonzero binomial coefficients on X,Y can be absorbed by variable rescaling. Compute the rank of multiplication by (X+Y)^k on each block as follows.

For each total input degree d, let I be the allowed X exponents i for X^iY^(d−i); let J=[l,r] be the allowed output X exponents at degree d+k. These are integer intervals because the caps and the weight constraint are linear in i. Skip empty slices. Make a graph on vertices l,…,r+1. For each i∈I whose interval [i,i+k] meets J, add one edge:
```
max(i,l) —— 1 + min(i+k,r).
```
This slice contributes (r−l+2) minus the number of graph components, counting isolated vertices. Sum over d and all named chain blocks.

**Proof.** In characteristic p, (1+z)^(p^h)=1+z^(p^h). Dividing by (1+z) shows the coefficients through degree k=p^h−1 are (−1)^j. Independent row/column sign changes therefore turn the (d,d+k) matrix into the columns 1_[i,i+k] restricted to J. The injective difference map from vectors on J to vectors on [l,r+1] adds the first value at l, takes successive differences, and appends minus the last value at r+1. It sends an interval indicator to the signed incidence column of its endpoints. Incidence rank is vertices minus components in every characteristic, by a spanning forest and the componentwise zero-sum constraints. Distinct d land in different homogeneous degrees, so their ranks add. The extra sentinel r+1 is essential: it records termination at the cutoff instead of dropping that endpoint.

The [weighted overlap work](https://github.com/eliottcassidy2000/math/blob/798a56de3d996f6dceae3c184034f21a776a2b0c/research/project11-boolean-overlap-filtered-symplectic-pivots.md) separates preserving rank from preserving the named filtration. Here named slice boundaries are kept. Outside the special exponents, the coefficient stencil can have holes or nonconstant amplitudes; the graph formula is not claimed for it. For k=p^h the two terms instead follow directly from the Frobenius power identity and the first-power two-monomial result.

## Exact replay

The program compares graph rank with direct elimination in 12,750 capped weighted blocks, including p=2,3,5 and powers k=1,2,3,4,7,8.
```js
const check = function(){
 const range=n=>Array.from({length:n},(_,i)=>i);
 function basis(a,b,u,v,L){return range(a).flatMap(i=>range(b).filter(j=>i*u+j*v<L).map(j=>[i,j]));}
 function comb(k,p){let C=[1];for(let s=1;s<=k;s++)C=Array.from({length:s+1},(_,h)=>((C[h]??0)+(C[h-1]??0))%p);return C;}
 function dense(a,b,u,v,L,k,p){
 const B=basis(a,b,u,v,L),C=comb(k,p),A=B.map(([j,l])=>B.map(([i,h])=>j+l===i+h+k?(C[j-i]??0):0));let r=0;
 for(let j=0;j<B.length&&r<B.length;j++){
 let pivot=A.findIndex((row,i)=>i>=r&&row[j]!==0);
 if(pivot<0)continue;
 [A[r],A[pivot]]=[A[pivot],A[r]];
 for(let i=r+1;i<B.length;i++)if(A[i][j]){
 const aa=A[r][j],bb=A[i][j];
 for(let h=j;h<B.length;h++)A[i][h]=((aa*A[i][h]-bb*A[r][h])%p+p)%p;
 }r++;
 }return r;
 }
 function graph(a,b,u,v,L,k){
 const B=basis(a,b,u,v,L),K=Object.groupBy(B,([i,j])=>i+j);let rank=0;
 for(const [d,I] of Object.entries(K)){
 const J=K[Number(d)+k];if(!J)continue;
 const lo=J[0][0],hi=J.at(-1)[0],parent=range(hi-lo+2);
 function root(t){while(t!==parent[t]){parent[t]=parent[parent[t]];t=parent[t];}return t;}
 for(const [i] of I){
   const s=Math.max(i,lo),t=Math.min(i+k,hi);
   if(s<=t){const x=root(s-lo),y=root(t+1-lo);if(x!==y){parent[x]=y;rank++;}}
 }
 }
 return rank;
 }
 let tests=0;
 for(const [p,k] of [[2,1],[2,3],[2,7],[3,2],[3,8],[5,4]])for(let a=2;a<=6;a++)for(let b=2;b<=6;b++)
 for(const [u,v] of [[1,1],[1,2],[2,1],[2,3],[4,2]])for(let L=1;L<=17;L++){
 if(graph(a,b,u,v,L,k)!==dense(a,b,u,v,L,k,p))throw Error([p,k,a,b,u,v,L]);tests++;
 }
 return {tests, example:range(20).map(i=>graph(7,8,2,3,i+8,3))};
};
console.log(check());
```
