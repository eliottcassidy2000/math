# Inversion preserves rank distance but spreads a marked chord flip

**Status: PROVED for a fixed marked Hamilton spine.** Uses the [paired-tiling inverse probes](hardy_paired_tiling_rank_probes_20261210.md). The rank graph described here is not the native blue metagraph: the latter measures [arc edits up to relabeling and converse](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796939638560039).

A marked first tile U is strictly upper triangular. Its probe chart is V=(I+U)^−1−I, also strictly upper triangular. Write d_r(U,W)=rank(U−W). Over any field inversion is an isometry:
```
(I+U)^−1 − (I+W)^−1 = (I+U)^−1 (W−U) (I+W)^−1.
```
Thus two tables at rank distance r remain at rank distance r even when their entries shift substantially. This holds simultaneously for every pair with one fixed frame; it does not descend to the quotient by changing the marked spine.

## A marked rank graph

Join two strict upper tables when their difference has rank one. Its shortest-path distance equals d_r. The lower bound is rank subadditivity. For the upper bound process the columns of a strict upper difference matrix from left to right, taking a new independent generator when needed. The generator first seen at column b has support in rows <b, and participates only in columns ≥b. Each generator times its coefficient row is therefore strictly upper triangular and has rank one. There are exactly r generators.

Over F₂ a nonzero rank-one strict upper matrix is uniquely xyᵀ with nonzero binary vectors x,y and max supp(x)<min supp(y). For maximum row a and minimum column b, there are 2^a·2^(n−1−b) choices, using zero-based indices. The graph degree is consequently (n−2)·2^(n−1)+1 for n≥2. For comparison the fixed marked single-chord graph has degree binom(n,2). Inversion is a graph automorphism of the rank graph, but need not preserve single-chord edges in Hamming coordinates.

## One chord flip, exact probe damage

In characteristic two let B=(I+U)^−1. Flipping chord (a,b), a<b, changes B by exactly
```
(B e_a)(e_bᵀ B).
```
The denominator in the rank-one inverse update is 1 because B_ba=0. The damage is a Cartesian product of the support of column a in rows ≤a and of row b in columns ≥b. Both include their original diagonal position. Thus max damaged row=a and min damaged column=b: the affected probe set recovers the exact original flip address.

Under uniform marked first tiles, the inverse free bits are uniform. The two factors in the size of the damage are independent with distributions 1+Binom(a,1/2) and 1+Binom(n−1−b,1/2). At the extreme long chord (0,n−1) exactly one probe moves; a central short chord can move a rectangle of quadratic size even though it is a unit rank edit. The comparison tracks *which addressed rectangle* changes, not just a marginal occupancy count, as in the seminar's distinction between [matching parities](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796939817620949) and [gluing marks](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796939840704649); neither Hamilton repair criterion is asserted here.

## Replay

Node.js. Expected `{ flips: 10650, rankPairs: 525821 }`. Exhausts all first tiles through order five for each displayed test.

```js
function rank(rows,n){
 const basis=Array(n).fill(0);let r=0;
 for(let x of rows)for(let i=n-1;i>=0;i--)if((x>>>i)&1){
  if(basis[i])x^=basis[i];else{basis[i]=x;r++;break;}
 }return r;
}
const count=x=>x.toString(2).replaceAll("0","").length;
const xor=(a,b)=>a.map((x,i)=>x^b[i]);
function inv(U,n){
 const B=Array.from({length:n},(_,i)=>1<<i);
 for(let i=n-1;i>=0;i--)for(let j=i+1;j<n;j++)if(U[i]&(1<<j))B[i]^=B[j];
 return B;
}
let flips=0,rankPairs=0;
for(let n=2;n<=5;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const A=Array.from({length:2**edges.length},(_,z)=>{
  const U=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(z&(1<<k))U[i]|=1<<j;});return U;});
 const B=A.map(U=>inv(U,n));
 for(let z=0;z<A.length;z++){
  for(let k=0;k<edges.length;k++){
   const [i,j]=edges[k], C=xor(B[z],B[z^(1<<k)]);
   const outer=B[z].map(x=>x&(1<<i)?B[z][j]:0);
   if(String(C)!==String(outer))throw Error("flip");
   flips++;
  }
  for(let t=0;t<z;t++){
   if(rank(xor(A[z],A[t]),n)!==rank(xor(B[z],B[t]),n))throw Error("distance");
   rankPairs++;
  }
 }
 if(A.filter(U=>rank(U,n)===1).length!==(n-2)*2**(n-1)+1)throw Error("degree");
}
console.log({flips,rankPairs});
```
