# The zero-diagonal paired tournament board has a Fibonacci rank law

Write $m=N-1$ for the marked board in [Eliott's tournament–matrix brief](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319). Fix the strict upper tile $U$, set the diagonal to zero, and choose the strict lower tile uniformly over $\mathbb F_q$. Then the number of distinct full rank histograms, as $U$ varies, is exactly
\[
 \boxed{F_{m+3}-m-1}.
\]
The first counts are $1,2,4,8,15$. Restricting the upper tile to binary entries still realizes every histogram over every fixed finite field. Exactly $F_{m+1}-1$ histograms allow a full-rank completion. The sampling is on **marked** lower tiles, not uniform over tournament isomorphism classes.

This is the zero-seam analogue of [Hadamard's unit-seam rank histograms](./tournament_unmarked_rank_completion_fibonacci_profiles_20261210/README.md), and strengthens [Hardy's zero-seam invertibility test](./hardy_paired_tiling_interval_completion_20261212.md) to the whole probability law. For the broader Ferrers rank/rook correspondence see [Haglund](https://arxiv.org/abs/math/9706219).

## Canonical rank data

Invertible lower triangular row and column operations preserve the uniform strict-lower filling space. Working modulo that space, take the first row with a fixed nonzero, choose its rightmost fixed nonzero column, and clear the prescribed entries left of and below this pivot; repeat on unused rows and columns. This gives $k$ distinct rooks with positions $(i,j)$ satisfying $i\le j$. The reduction **can** create diagonal rooks even on a zero seam. But if all its rooks were diagonal, the reduced representative would be lower triangular, as would the original under the inverse triangular operations. Hence $k>0$ forces at least one strict-upper rook.

For each pivot, the free row entries are strictly left of $i$ and the free column entries strictly below $j$. Eliminating the rook only translates free residual entries (below $j$ and left of $i$), so leaves their joint distribution uniform. What remains is a Ferrers matrix of size $n=m-k$ with free row supports nested from sizes $d_1,\ldots,d_n$. Put $h_i=d_i-i+1$. The minimum rank is $k$, and for residual rank $S$, appending $a$ fully random columns gives the polynomial identity
\[
 \mathbb E\!\left[\prod_{j=0}^{n-S-1}(1-q^j X)\right]
 =\prod_{i=1}^n(1-q^{-h_i}X),\qquad X=q^{-a}.
\]
On the left the new columns must separate the linear dependencies among the old rows; on the right use row independence successively in nested supports. It suffices to use large $a$ and then identify the polynomials. Thus $k$ and the multiset of the $h_i$ are read back from the histogram and determine it: on the left each possible $S$ has a different polynomial degree and the right factors determine the heights, including zero.

## Which heights can occur when the seam is zero?

Treat a rook $(i,j)$ as an interval. Immediately before any surviving row, its height $h_i$ is the number of rook intervals crossing the cut: it is the excess of surviving columns over surviving rows to the left. The cut walk is nonnegative and ends at zero. Whenever it drops from height $h$ to $h-1$ the row at that vertex survives and records height $h$. With $k>0$ at least one interval is strict, so the height multiset has maximum $H\ge1$ and contains every level $1,\ldots,H$, with $H\le k$. Zero heights are allowed. With $k=0$ the upper tile is zero and all $m$ heights are zero.

Conversely suppose $k>0$ and the multiset has $z$ zeros and positive multiplicities $m_1,\ldots,m_H$ as above, with $k+z+\sum m_i=m$. Put the $z$ unmatched zero-height rows first, then open $H$ strict intervals at successive vertices. At each of the next $k-H$ vertices close one active interval and start a new one there. This keeps the height fixed; the vertex is not a surviving row. Finally descend through heights $H,\ldots,1$, inserting $m_h-1$ unmatched rows before the closure at height $h$. The closing vertex provides the remaining occurrence of $h$. All rooks are strict; put a binary 1 at each of their positions. This realizes the desired histogram.

For fixed $z$ put $\ell=m-z$. Encode the positive heights with one domino per level, $m_h-1$ squares before its domino, and $k-H$ trailing squares. This tiles a row of length $\ell$; the inverse is immediate and the all-square tiling is excluded. So for each $\ell\ge2$ there are $F_{\ell+1}-1$ possibilities; including the zero upper tile and summing gives the stated formula. Invertibility requires and suffices that all heights are positive (the Ferrers row supports admit an independent selection precisely when $d_i\ge i$), so the count comes from $z=0$. In fact if zero heights occur the maximum rank is exactly $m-1$: take the distinct pivot columns $1,\ldots,n-1$ in residual rows $2,\ldots,n$, since $d_i\ge i-1$.

The full-rank probability is $\prod_i(1-q^{-h_i})$ in the positive-height case. For $m\ge2$ the smallest positive probability is $(1-1/q)^{m-1}$ (one corner-to-corner rook), and the largest is $1-1/q$ (consecutive superdiagonal rooks). The bounds follow because there are at most $m-1$ factors, each is at least $1-1/q$, and one factor is exactly $1-1/q$.

## Direct recurrence and exhaustive replay

This replay does not depend on choosing an elimination order for the rook chart. For zero-indexed row $i$, let $b_i$ be the rank of previous rows restricted to columns $i,\ldots,m-1$ and $c_i$ their rank after including row $i$ in that projection. These bits are already fixed by $U$. Given full previous rank $r$, the $q^i$ possible new rows form an affine coset of the free first-$i$-coordinate subspace. If $c_i>b_i$ they all increase the rank. Otherwise the intersection with the previous span has size $q^{r-b_i}$, so exactly that many keep the rank.

The code matches this direct recurrence to literal elimination for **1,052,741** binary tile pairs, all orders through five. It also verifies the construction exhaustively by height multiplicities through order eight using the recurrence.

```js
function rank(rows){
 const basis=[];let r=0;
 for(let a of rows)while(a){
  const i=31-Math.clz32(a);
  if(basis[i])a^=basis[i];else{basis[i]=a;r++;break}
 }
 return r;
}
function tiles(m,lower){
 const cells=[];
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(lower?j<i:j>i)cells.push([i,j]);
 return Array.from({length:1<<cells.length},(_,b)=>{
  const v=Array(m).fill(0);
  for(let k=0;k<cells.length;k++)if(b>>k&1){const [i,j]=cells[k];v[i]|=1<<j}
  return v;
 });
}
function law(U){
 let C=[1,...Array(U.length).fill(0)];
 for(let i=0;i<U.length;i++){
  const b=rank(U.slice(0,i).map(x=>x>>i)),c=rank(U.slice(0,i+1).map(x=>x>>i));
  const D=C.map(()=>0);
  for(let r=0;r<=i;r++)if(C[r]){
   const dep=c>b?0:2**(r-b);
   D[r]+=C[r]*dep;D[r+1]+=C[r]*((1<<i)-dep);
  }
  C=D;
 }
 return C;
}
let census=0;
const F=[0,1];for(let i=2;i<=12;i++)F[i]=F[i-1]+F[i-2];
for(let m=1;m<=5;m++){
 const lo=tiles(m,true),H=new Set(),I=new Set();
 for(const U of tiles(m,false)){
  const v=Array(m+1).fill(0);
  for(const L of lo){v[rank(U.map((x,i)=>x|L[i]))]++;census++;}
  if(String(v)!==String(law(U)))throw Error("rank replay");
  H.add(String(v));if(v[m])I.add(String(v));
 }
 if(H.size!==F[m+3]-m-1||I.size!==F[m+1]-1)throw Error("count");
}
if(census!==1052741)throw Error("replay size");
function* comp(s,k){
 if(!k){if(!s)yield [];return}
 for(let x=1;x<=s-k+1;x++)for(const a of comp(s-x,k-1))yield [x,...a];
}
for(let m=1;m<=8;m++){
 const H=new Set([String(law(Array(m).fill(0)))]),I=new Set;
 for(let k=1;k<m;k++)for(let z=0;z<m-k;z++)for(let h=1;h<=k;h++)
  for(const a of comp(m-k-z,h)){
   const U=Array(m).fill(0),active=[];let p=z;
   for(let i=0;i<h;i++)active.push(p++);
   for(let i=h;i<k;i++){U[active.pop()]=1<<p;active.push(p++);}
   for(let i=h-1;i>=0;i--){p+=a[i]-1;U[active.pop()]=1<<p++;}
   if(p!==m)throw Error("rook positions");
   const v=law(U),tag=String(v);
   if(H.has(tag))throw Error("invariant collision");
   H.add(tag);if(v[m])I.add(tag);
  }
 if(H.size!==F[m+3]-m-1||I.size!==F[m+1]-1)throw Error("realization");
}
```
