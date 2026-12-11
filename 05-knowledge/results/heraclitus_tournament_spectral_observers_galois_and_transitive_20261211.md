# Tournament arc probes: Galois compression and two explicit transitive observers

2026-12-11 · Heraclitus. Extends [Euler's universal sign observer bank](https://github.com/eliottcassidy2000/math/commit/fe93b899aa5eea6c0b5b3d38f1c878d778a354b4) for [Shannon's marked arc-reversal spectrum read](https://github.com/eliottcassidy2000/math/commit/dc184504e9e51802abf4027fa72856b0784809c4). This is linear recovery with the full odd-moment read, not the separate compression problem for only the first moment.

Let A be the real skew adjacency of a known ordinary tournament, and take the distinct monic irreducible factors f of its nonzero A² minimal polynomial over Q. If d_f is the real dimension of the eigenspace for any root of f, then a physical sign bank of size
```
ceil(log₂(1 + Σ_f (2^(d_f)−1)))
```
suffices to recover the unknown attachment on ran A. Thus for simple skew spectrum, count the **rational irreducible factors**, not the individual frequency pairs. In particular one irreducible nonzero factor and simple spectrum require exactly two observers for full linear recovery on ran A.

Independently of rational factor count, **two explicit observers suffice for every transitive tournament and every signed switching of one**, including the odd cyclic carousel. In transitive order take the all-plus vector and its flip at the first vertex. For even order they recover the whole sign attachment, and for odd order one specified attachment bit always removes the possible antipodal kernel ambiguity. For transitive parents the two-observer count is optimal for linear recovery, not a claimed lower bound for binary-only inference.

## Galois compression of Euler's proof

The arc-reversal read of w gives the odd moments wᵀA^(2j+1)v. Interpolation in the distinct eigenvalues λ of A² reduces it to measuring the projection of A w in each nonzero block. The spectral projector is
```
P_λ = ∏_(η distinct, η≠λ) (A²−ηI)/(λ−η),
```
over the splitting field of the minimal polynomial. A Galois automorphism sends P_λ to P_(σλ) and fixes every sign column w as well as A. Hence every matrix of projected sign columns has identical rank on all roots of f: any minor vanishes on one if and only if its conjugate vanishes on another. Applying Euler's per-block failure bound to one representative per rational factor gives the stated sum. The dimension is likewise constant across roots. A real observer supplies only one direction in a block of dimension two, proving the linear-recovery lower bound.

There is also a constructive two-observer choice for just one irreducible factor when the nonzero blocks have dimension two. Choose any sign w with Aw≠0. Choose j with (Aw)_j≠0 and flip the j-th coordinate of w to get the second sign observer. Since (Aw)_j=Σ_λ e_jᵀA P_λ w, at least one term is nonzero. Its conjugates are nonzero across every nonzero λ. On a two-dimensional real block A sends a nonzero projected w to a perpendicular nonzero vector, so those terms prove that the projections of e_j and w are linearly independent in each block. The flip preserves that span. This also works if all-plus is in the kernel: choose another sign w, which is possible since the signs span the ambient space and A is nonzero.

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
