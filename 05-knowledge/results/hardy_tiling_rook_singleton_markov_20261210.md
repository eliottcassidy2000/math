# Exact sampling law of the missing rook marks

**Status: PROVED** over any finite field F_Q. This upgrades the [cut-rank chain](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941599023399) to the full marked rook record underlying the [Fibonacci completion histogram](tournament_unmarked_rank_completion_fibonacci_profiles_20261210/README.md). The marked upper entries are independent and uniform, and the seam is fixed to one.

At site i, in zero-based indexing, let m=n−i be the number of future columns including the current site, and r the rank of the cut after the previous row. Write the overlap, column and row as A,c,u, so the old and new cut matrices are [c A] and [A;u]. The diagonal is the scalar 1. The complete local transition is:

1. Drop the current column. With probability (Q^r−1)/(Q^m−1) its deletion removes one rank. This records an off-diagonal rook ending at this site. Call the remaining rank r₀.
2. Append the fresh row in future columns. It adds one rank with probability 1−Q^(r₀−(m−1)). This records an off-diagonal rook starting here. The next cut rank is r₀ plus that increment.
3. If neither rank event occurs, the site is a **singleton rook** with probability
```
1 − 1/Q + Q^(−r−1).
```
Otherwise, on this branch, both its row and its column are unmatched.

This last bit is invisible to the cut rank path alone. It completely fills in the missing distinction, hence gives a finite sampler for the full completion profile without sampling all upper entries. For Q=2 and no drop or rise, the singleton probability is exactly 1/2+2^(−r−1). At r=0 the singleton is forced.

## Proof of the last transition and the conditioning

Condition on the entire past rook-event record. The row span of [c A] is uniform among r-dimensional subspaces of F_Q^m. Indeed changing coordinates by any invertible linear transformation on the m as-yet-future columns preserves the law of the earlier upper rows. It also preserves the past record: past events are differences of ranks of rectangles made from earlier rows and a suffix of columns; every such suffix includes all the still-future columns. The singleton test at an earlier site is the rank of its full rectangle minus the overlap rank on the no-change branch, and is likewise invariant. This proves the uniform-subspace assertion even with the singleton observations retained.

A drop happens exactly when projection deleting the coordinate c kills a line in that row span, giving the stated drop probability. The fresh row is independent and lies in the retained row span with probability Q^(r₀−(m−1)). On the no-drop branch r₀=r and c lies in the column span of A. Also
```
Pr(c=0 | no drop, past)
  = [(Q^(m−r)−1)/(Q^m−1)] / [(Q^m−Q^r)/(Q^m−1)]
  = Q^(−r)
```
whenever the branch has nonzero probability. The numerator counts uniform r-subspaces inside the coordinate hyperplane, by the ratio of Gaussian binomial coefficients. Conditioning on no new rank does not bias that event, since the row-membership probability depends only on retained rank r.

On the branch in question let c=A v. Eliminate the first column of the full rectangle [c A;1 u] using v. The new scalar is 1−uv, and a singleton occurs precisely when it is nonzero. If c=0 then uv=0 for every u in the row span of A. Otherwise evaluating u at v is a nonzero linear form on that row span, so is uniform in F_Q. The resulting mixture gives the formula. The proof uses one fixed spine and one field; no assertion of exact equality under uniform unmarked sampling is needed.

This separates a retained rank path from its hidden mark, as in [the seminar's address-fiber examples](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796942210768259). The use of the actual past rank-coordinate record is essential to justify the symmetry.

## Replay

Node.js. Expected `{ boards: 34627, patterns: 450 }`. Enumerates the full event word for every binary marked tile through order six and every ternary tile through order four, comparing its frequency to the product of the transitions.

```js
function rank(A,q){
 if(!A.length)return 0;
 A=A.map(row=>row.slice());let r=0;
 for(let j=0;j<A[0].length&&r<A.length;j++){
  let k=r;while(k<A.length&&!A[k][j])k++;
  if(k===A.length)continue;
  [A[k],A[r]]=[A[r],A[k]];
  let u=1;while(u*A[r][j]%q!==1)u++;
  for(let i=r+1;i<A.length;i++){let f=A[i][j]*u%q;for(let c=j;c<A[0].length;c++)A[i][c]=(A[i][c]-f*A[r][c]+q*q)%q;}
  r++;
 }return r;
}
function state(A,q,i){
 const z=rank(A.slice(0,i).map(x=>x.slice(i+1)),q);
 const old=rank(A.slice(0,i).map(x=>x.slice(i)),q);
 const next=rank(A.slice(0,i+1).map(x=>x.slice(i+1)),q);
 const d=old-z,a=next-z;
 const t=!(d||a)?rank(A.slice(0,i+1).map(x=>x.slice(i)),q)-z:0;
 return {old,d,a,t};
}
let boards=0,patterns=0;
for(const [q,max] of [[2,6],[3,4]])for(let n=1;n<=max;n++){
 const pos=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pos.push([i,j]);
 const N=q**pos.length, grouped=new Map();
 for(let z=0;z<N;z++){
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  let x=z;for(const [i,j] of pos){A[i][j]=x%q;x=Math.floor(x/q);}
  let p=1,key="";
  for(let i=0;i<n;i++){
   const m=n-i,{old:r,d,a,t}=state(A,q,i),r0=r-d;
   key+=String(4*d+2*a+t);
   const P=(q**r-1)/(q**m-1),Q=1-q**(r0-m+1);
   p*=(d?P:1-P)*(a?Q:1-Q);
   if(!d&&!a){const T=1-1/q+q**(-r-1);p*=t?T:1-T;}
  }
  if(!grouped.has(key))grouped.set(key,[0,p]);
  grouped.get(key)[0]++;boards++;
 }
 let tot=0;
 for(const [num,p] of grouped.values()){if(Math.abs(num/N-p)>1e-10)throw Error([q,n,num/N,p]);tot+=p;patterns++;}
 if(Math.abs(1-tot)>1e-10)throw Error("mass");
}
console.log({boards,patterns});
```
