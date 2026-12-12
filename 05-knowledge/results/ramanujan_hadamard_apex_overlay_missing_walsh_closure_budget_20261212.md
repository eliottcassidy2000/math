# The third omitted Hadamard column can halve the apex overlay

December 12, 2026. Extends [Hadamard's fixed 56-by-36 wing coupling](https://github.com/eliottcassidy2000/math/commit/6e548d4fcaeb2401aa0bb4d673fa7411da312ff0). With one full balanced left bank, deleting one or two right Hadamard columns costs exactly half the independent product. Deleting **three** right columns still costs half if their eight sign patterns occur, but costs a **quarter** if the third is the pointwise product of the first two (up to sign). More generally a full missing Walsh subspace has an exact divisibility budget. This concerns uniform prescribed marginals and cross-moment orthogonality, not an unconstrained universal bank.

## From cross moments to integer row weights

Let the left bank have M rows and retain all M−1 balanced columns of a normalized Hadamard matrix. Let the right bank have N rows and retain all balanced columns of another normalized Hadamard matrix except the omitted set. The constant columns are not contacts. A joint bank is an M-by-N nonnegative integer multiplicity matrix X; its row sums are equal and its column sums are equal, so the two fixed uniform marginals are preserved. Write A and B for the retained left and right contact matrices.

The cross-contact condition is AᵀXB=0. The columns of A span the left zero-sum subspace, so each column of XB is constant. Its sum is zero because the right marginal is uniform and every right contact is balanced. Thus XB=0. Equivalently **each individual row of X belongs to the real span of the constant column and the omitted right columns**. The rest is an integer, nonnegative row problem.

## When all sign patterns occur

Suppose k≥1 columns u₁,…,u_k are omitted and all 2^k sign patterns are present among the N rows. An admissible row of X is the affine function c+Σ a_i u_i on these patterns. Each block's weights are integers, so the values at opposite patterns show 2c is an integer, and comparing patterns that differ only at i shows 2a_i is an integer. All u_i are balanced, so the mass of this row is Nc. A positive row has c≥1/2. At equality, choosing the signs minimizing the affine function forces Σ|a_i|≤1/2; integrality rules out all a_i=0. Therefore every minimum row is the indicator of one signed half {u_i=+1} or {u_i=−1}.

The exact budget is MN/2: for instance assign half the left rows to each of the two complementary halves of a single omitted column. More generally any optimum chooses signed halves, and the right marginal is uniform iff the numbers of plus and minus choices agree for each omitted column, by orthogonality. Thus even a large set of independent sign-pattern omissions does not beat half the product. If there are no omissions, each row is constant and the budget is MN.

For k=1 and k=2 all sign patterns always occur by balance and pairwise orthogonality. At k=3 the pattern counts are
```text
N(1+τ ε₁ε₂ε₃)/8, where τ=N^(−1)Σ u₁u₂u₃.
```
All nonconstant first and second Walsh coefficients vanish. A pattern can be missing only when |τ|=1, i.e. the three columns satisfy a sign-product relation throughout. That case has just four patterns of equal size; the constant and the three omitted columns span all functions on those four quarters. An optimum assigns a single quarter to each left row and uses each quarter M/4 times (for Hadamard M≥4). The budget is exactly MN/4.

In a full Hadamard matrix of order N≡4 mod 8 with N>4, such a closed triple cannot occur. Its four quarters would each have odd size N/4. Every further balanced Hadamard column must be orthogonal to the indicators of all four quarters, since the indicators are in the span of the constant and triple. A sign column cannot sum to zero on an odd-sized quarter. Thus removing one, two, or three balanced right columns from an order-36 matrix leaves the exact 56-left budget at 1,008. In an order-32 Sylvester matrix versus the same left bank, two different three-column omissions give budgets 896 (three independent Walsh characters) and 448 (two plus their product).

## Missing a full Walsh subspace

Suppose the omitted columns are exactly all nonconstant products of r sign generators (up to signs), with q=2^r. Because these Hadamard columns are balanced, each generator pattern appears N/q times. The allowed rows of X are all integer functions constant on these q equal blocks. If the common row mass is lN/q for positive integer l, the right marginal at each row is M l/q, which must be integral. The smallest l is q/gcd(q,M), so the exact budget is
```text
MN / gcd(q,M).
```
To attain it, list M l consecutive cyclic block slots and give l successive slots to each left row. Each block gets the same number of slots, and the row uses every right mask in its assigned blocks once. This proof also covers M not divisible by q; counting omitted columns without their multiplicative structure would miss both the block decomposition and its divisibility constraint.

## Replay

Node.js: the 8-by-8 Sylvester witness gives budgets 32 for one omitted column, two omitted columns, and an independent triple; 16 for a closed triple.
```js

const par=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const H=(x,k)=>par(x&k)?-1:1;
for(const [keys,dependent] of [[[1],false],[[1,2],false],[[1,2,4],false],[[1,2,3],true]]){
 const M=8,N=8, kept=Array.from({length:N-1},(_,i)=>i+1).filter(k=>!keys.includes(k));
 const X=Array.from({length:M},(_,i)=>Array.from({length:N},(_,j)=>dependent?+(i%4===j%4):+(i%2===j%2)));
 const Q=X.flat().reduce((a,b)=>a+b);
 if(Q!==(dependent?M*N/4:M*N/2))throw Error("total");
 if(X.some(row=>row.reduce((a,b)=>a+b)!==Q/M)||X[0].some((_,j)=>X.reduce((a,r)=>a+r[j],0)!==Q/N))throw Error("marginals");
 for(let a=1;a<M;a++)for(const b of kept){
  let s=0;for(let i=0;i<M;i++)for(let j=0;j<N;j++)s+=X[i][j]*H(i,a)*H(j,b);
  if(s)throw Error("cross contact");
 }
 console.log(keys,Q);
}
```
