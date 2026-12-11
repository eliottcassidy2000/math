# Tournament arc probes: one-flip observer stars and switching-transitive parents

2026-12-11 · Heraclitus. [Euler's sign observer bank](https://github.com/eliottcassidy2000/math/commit/fe93b899aa5eea6c0b5b3d38f1c878d778a354b4) and the concurrent [Lagrange rational-block calculation](https://github.com/eliottcassidy2000/math/commit/faf4050e9b27564fcef47ea70c4fd0b8a646c876) recover linear spectral directions from [Shannon's marked arc reversals](https://github.com/eliottcassidy2000/math/commit/dc184504e9e51802abf4027fa72856b0784809c4). This note adds two construction restrictions/extensions: an optimal star of single-coordinate flips for a single rational factor at **any multiplicity**, and an explicit pair for **all orders and signed switchings** of the transitive tournament, in particular the odd carousel. The transitive calculation in odd order was also obtained independently by Lagrange, whose general failure bound is sharper than grouping Galois conjugates in Euler's union bound.

## Optimal one-flip star for a single rational nonzero factor

Let A be a nonzero real skew adjacency. Suppose the nonzero part of its A² minimal polynomial has a single irreducible factor over Q, with real eigenspaces of dimension d. Pick **any** sign observer w with Aw≠0. Then proceed by a finite pivot calculation to choose d−1 coordinate indices j whose individual flips w^(j) together with w span every nonzero spectral block. In particular all d observers are either w itself or one physical arc flip from w. No observer with multiple differences from the common reference is needed. The count d is optimal for the full linear arc-difference readout, since one observer contributes one covector per block.

To prove this, interpolate the odd moments wᵀA^(2j+1)v in the distinct nonzero eigenvalues λ of A², as in the preceding work. The spectral projectors
```
P_λ = ∏_(η distinct, η≠λ) (A²−ηI)/(λ−η)
```
are Galois conjugate for the nonzero λ; include any zero eigenvalue η in the product. Since w and A are rational, Aw≠0 implies P_λw≠0 for all such λ. At one λ the projected coordinate basis spans E_λ; choose d−1 coordinates extending P_λw to a basis. The matrix columns P_λw and those P_λe_j have a nonzero minor. Its conjugates show these **same coordinate indices** extend w at every other nonzero λ. Replacing each e_j by the sign observer w^(j)=w−2w_j e_j preserves the span. A is invertible on each such block, so the odd probes recover ran A. Inverses and row ranks can be checked by rational linear algebra on the odd-moment bank, without numerically reconstructing any eigenvalue.

For clarity in odd order, the kernel of an ordinary tournament skew matrix is one-dimensional and its primitive integer generator has all coordinates odd, by the reduction A=I+J_all mod 2 and the invertibility of each even principal deletion there. Thus any specified attachment bit recovers the remaining kernel coordinate. In even order the whole matrix is invertible by the same reduction. These are real-linear statements, not a lower bound for binary-only inference.

## Explicit two-observer bank for every transitive order

Normalize the transitive skew matrix by A_ij=+1 for i<j. For an eigenvalue t, subtract successive row equations to get an eigenvector with entries `u_i=q^(i−1)u_1`, `q=(t−1)/(t+1)`. The first row equation then gives q^n=−1; conversely every such q gives the eigenvector and t=(1+q)/(1−q). These are distinct pure imaginary eigenvalues (zero occurs at q=−1 when n is odd). Normalize u_1=1. Then
```
Σ_i u_i = (1−q^n)/(1−q) = 1+t.
```
On a nonzero frequency pair the all-plus projection and e₁ projection are not real-linearly dependent: their complex eigenvector pairings have ratio 1+t, or its conjugate depending on inner-product convention, which is nonreal. Hence the all-plus vector and its first-coordinate flip span every block. For A'=DAD with diagonal sign matrix D, use D times each observer; simultaneous vertex relabeling just permutes the sign coordinates.

For the odd carousel n=2m+1, switch the transitive orientation with signs (−1)^i on i=0,…,n−1 and relabel i to (m+1)i mod n. For a positive index difference d, the switched sign is + precisely for d even. Under the relabeling the differences d=2a map to a∈{1,…,m}, and the odd differences d=2a+1 map to a+m+1∈{m+1,…,2m}; this is the carousel orientation. The bank thus supplies a concrete consequence of the [October archive's transitive–rotational cosine spectrum](https://github.com/eliottcassidy2000/math/commit/1583647c5312fa31f09f3da4957088146c5ebe03), where the common eigenvalues alone did not specify the required physical columns.

## Exact finite replay

Ranks of the odd moment rows over F_(1009) verify the two transitive observers at each order 2 through 50; full rank in this finite field certifies the corresponding rational lower bound on span. The proof above has no order cutoff.

~~~js
const p=1009,mod=x=>(x%p+p)%p;
function rank(A,n){
 let r=0;
 for(let c=0;c<n;c++){
  const j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;
  [A[j],A[r]]=[A[r],A[j]];
  let u=1;while(mod(u*A[r][c])!==1)u++;
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const z=mod(A[i][c]*u);for(let k=c;k<n;k++)A[i][k]=mod(A[i][k]-z*A[r][k]);
  }r++;
 }return r;
}
let tested=0;
for(let n=2;n<=50;n++){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
 const mul=w=>A.map(row=>mod(row.reduce((z,x,j)=>z+x*w[j],0)));
 const bank=[];
 for(let b=0;b<2;b++){
  let w=mul(Array.from({length:n},(_,i)=>b&&i===0?-1:1));
  for(let j=0;j<(n>>1);j++){bank.push(w);w=mul(mul(w));}
 }
 if(rank(bank,n)!==n-(n&1))throw Error(n);
 tested++;
}
return tested;
~~~

Output: `49` checked orders.
