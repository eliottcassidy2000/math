# Multi-flip inverse damage has an exact rook-profile law

**Status:** for binary marked tiles with a fixed Hamilton spine. Extends [Hardy's single-flip rectangle](hardy_tiling_inverse_rank_isometry_20261210.md). This does not describe the unlabeled blue metagraph.

Let $U$ be the strict upper tile and $\Delta$ any simultaneous chord flip pattern. Only observe the inverse difference $D=(I+U+\Delta)^{-1}-(I+U)^{-1}$, not the original inverse. The ranks of all southwest rectangles of $D$ agree with those of $\Delta$. If $\Delta$ has at most one flip per row and column, those ranks recover **every original flip address**, irrespective of $U$.

For arbitrary flips all crossing one fixed cut, those same ranks are exactly the information visible in this experiment under a uniform marked base tile: two patterns with different profiles have disjoint damage supports, and any two patterns with the same profile give identical laws. The law is uniform on an orbit, whose cardinality has a closed formula below.

## Exact address recovery without the original tile

For an upper unitriangular matrix $B=(I+U)^{-1}$ and its perturbed counterpart $B'$, the inverse identity gives $D=B\Delta B'$ over $\mathbf F_2$. Rows at least $i$ only combine rows at least $i$ under left multiplication by $B$. Columns at most $j$ only combine columns at most $j$ under right multiplication by $B'$. Both restricted transformations stay invertible. Thus $r(i,j)=\operatorname{rank}D_{[i,n]\times[1,j]}$ is unchanged from the same rectangle of $\Delta$. For a rook pattern, $r(i,j)$ counts its occupied cells in that rectangle. Therefore the flip at $(i,j)$ is read from
$$
r(i,j)-r(i+1,j)-r(i,j-1)+r(i+1,j-1).
$$
With $k$ such flips, $O(k\log n)$ adaptive southwest-rank queries suffice: binary-search the row locations using the full-column cumulative ranks; then binary-search each hit column from bottom row to top, subtracting the already-known lower-row contributions. This is a probe upper bound, not an optimality claim.

## Cross-cut damage is a uniform orbit

Write the flip matrix as the sole off-diagonal block $A$, between $m$ old rows and $n$ future columns. Then $\Delta B\Delta=0$ by upper triangularity. The inverse update gives $D=B\Delta B$, whose only nonzero block is $LAR$ with $L,R$ the two diagonal blocks of $B$. Uniform $U$ makes these independent uniform upper unitriangular matrices, since the inversion map is a bijection of upper unitriangular matrices. Hence the damage is uniform on the two-sided orbit of $A$.

Over $\mathbf F_2$, this orbit is determined exactly by the southwest ranks, a reverse-row version of the [classical rank-profile invariant](https://arxiv.org/abs/1601.01798). Directly, in the first nonzero column take the bottommost nonzero entry as pivot; row additions clear above it, and column additions clear to its right. These are all upper unitriangular operations. Recurse after removing that row and column. The resulting rook matrix is unique because its cells are the mixed differences of the invariant rectangle ranks. This proves the stated statistical equivalence even for patterns with different numbers of flips. For instance a bottom singleton in a column and that singleton with an additional top flip in the same column have identical damage laws.

## Orbit size and exact damage entropy

For canonical rook positions $(a_i,b_i)$ with indices starting at one, let $c$ count the concordant pairs $a_i<a_j,\ b_i<b_j$. The orbit has size
$$
2^{\,\sum_i(a_i-1+n-b_i)-c}.
$$
To count the stabilizer write $LA=AS$ with $S=R^{-1}$. A pivot column of $L$ has $a_i-1$ candidate off-diagonal entries, and a pivot row of $S$ has $n-b_i$. Outside the pivot subrows or subcolumns the corresponding entries are forced zero. At each pivot pair, if both entries exist, they are constrained to equal each other rather than independently to zero; this removes one constraint exactly for the concordant pairs. Entries neither in those columns of $L$ nor in those rows of $S$ are unrestricted. Each imposed relation concerns a distinct variable or distinct pair of variables, yielding the formula by orbit–stabilizer. The exponent is exactly the conditional Shannon entropy in bits of the full damage block given the flip pattern; for one rook it recovers the size count of Hardy's rectangles.

## Replay

Exhausts binary cross-cut patterns with each side at most three, and all left/right upper unitriangular actions. It checks both the orbit classes and equal frequencies within each orbit. Expected: `{ matrices: 682, actions: 35026 }`.

```js
function rank(A,n){
 let basis=Array(n).fill(0),v=0;
 for(let x of A)for(let c=n-1;c>=0;c--)if((x>>c)&1){
  if(basis[c])x^=basis[c];else{basis[c]=x;v++;break;}
 }return v;
}
function mul(A,B){return A.map(x=>B.reduce((s,y,i)=>s^(((x>>i)&1)?y:0),0));}
function upper(n){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 return Array.from({length:2**es.length},(_,m)=>{
  const A=Array.from({length:n},(_,i)=>1<<i);
  es.forEach(([i,j],k)=>{if((m>>k)&1)A[i]^=1<<j;});return A;
 });
}
function profile(A,n){
 const r=(i,j)=>rank(A.slice(i).map(x=>x&((1<<j)-1)),n);
 const rooks=[];
 for(let i=0;i<A.length;i++)for(let j=0;j<n;j++)
  if(r(i,j+1)-r(i+1,j+1)-r(i,j)+r(i+1,j))rooks.push([i,j]);
 return rooks;
}
let matrices=0,actions=0;
for(let m=1;m<=3;m++)for(let n=1;n<=3;n++){
 const us=upper(m),vs=upper(n),orbits=new Map();
 for(let b=0;b<2**(m*n);b++){
  const A=Array.from({length:m},(_,i)=>(b>>(i*n))&((1<<n)-1));
  const rp=profile(A,n),key=JSON.stringify(rp);
  let exp=rp.reduce((s,[i,j])=>s+i+n-1-j,0);
  for(const [i,j] of rp)for(const [k,l] of rp)if(i<k&&j<l)exp--;
  const D=new Map();
  for(const L of us)for(const R of vs){
   const v=mul(mul(L,A),R).join(",");D.set(v,(D.get(v)||0)+1);actions++;
  }
  const expected=2**exp;
  if(D.size!==expected||[...D.values()].some(x=>x!==us.length*vs.length/expected))throw Error({A,rp,expected});
  const list=[...D.keys()].sort().join(";");
  if(orbits.has(key)&&orbits.get(key)!==list)throw Error({A,rp});
  orbits.set(key,list);
  for(const z of D.keys())if(JSON.stringify(profile(z.split(",").map(Number),n))!==key)throw Error("profile");
  matrices++;
 }
}
console.log({matrices,actions});
```
