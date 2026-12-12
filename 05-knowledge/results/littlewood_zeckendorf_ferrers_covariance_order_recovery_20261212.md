# The 55-cell Zeckendorf block remembers digit order in its covariance

Take the incidence matrix of the [Fibonacci picture](https://commons.wikimedia.org/wiki/File%3AZeckendorf_representations_89px.svg): each legal m-digit word is a row, each digit a column. Thus the 55-cell block means m=8 and the whole 89-cell block m=9. The entries may equally be carried as the marked cross arcs of [a rectangular tournament seam](https://github.com/eliottcassidy2000/math/commit/7c0fcb7b19d12193ebfa609d611fbfc116907003). Let K be the *centered* column Gram matrix divided by the number of rows (equivalently the digit covariance for a uniformly chosen legal word).

**Without digit names, the full K recovers the digit order up to reversal.** Its matrix inverse has a nonzero off-diagonal exactly at consecutive positions. Across any one cut, the cross-covariance of the two sides has rank exactly one. Thus gluing has one second-moment channel, but identifying it still depends on the positions rather than an aggregate correlation total. This is a different observer from the [Gilbreath phase rank](./littlewood_fibonacci_multiseam_exact_gilbreath_rank_20261212.md), which can retain more than one phase across several fixed blocks.

## Exact entries

Use F_0=0, F_1=1, positions i=1,...,m, and N=F_(m+2). For i<=j,
```
N² K(i,j) = (-1)^(j-i) F_i F_(i+1) F_(m-j+1) F_(m-j+2).
det K      = (F_1 F_2 ... F_m)² / N^(m+1).
(K^(-1))(i,i+1) = N / (F_(i+1) F_(m-i+1)).
```

First, fixing X_i=1 forces its neighboring positions to zero, so the count is F_i F_(m-i+1). Fixing X_i=0 splits the legal word into free left and right pieces, with count F_(i+1) F_(m-i+2). Conditional on the digit at i, the rest to its right is independent of all earlier digits. Let V_i=Var(X_i) and
```
beta_i = E[X_(i+1) | X_i=1] - E[X_(i+1) | X_i=0]
       = -F_(m-i) / F_(m-i+2).
```
For the second term take a free legal suffix of length m−i and count the suffixes beginning with one. Then K(i,j)=V_i product of beta_l for i<=l<j. The product telescopes to the displayed formula. In particular any rectangle i<=cut<j splits into a product of a nonzero row factor and a nonzero column factor, including its alternating sign. The explicit normalization is useful: in the interior of larger and larger blocks the next-step correlation multiplier tends to −phi^(-2), not to a shift-independent constant.

For the inverse, subtract beta_i times the centered X_i from centered X_(i+1) to form an innovation. Innovations are uncorrelated with the entire past, since their conditional mean is zero. Their variances are u_1=V_1 and
```
u_(i+1) = (1-P(X_i=1)) * (-beta_i) * (1+beta_i).
```
All are positive. If L is unit lower bidiagonal with L(i+1,i)=−beta_i, then L K L^T=diag(u). Consequently K^(-1)=L^T diag(1/u) L has exactly the stated adjacent nonzero entries and no longer-range ones. Its off-diagonal support is a path, yielding order recovery under an arbitrary column permutation. The determinant is product(u), which telescopes to the formula above. The same qualitative conclusion survives any product of positive per-site weights on legal words, because the two-state Markov conditional still has a strictly negative beta_i and positive innovations.

## Which information survives flattening?

The full matrix recovers order, and the rank-one cross-cut response is the two-state Fibonacci grammar seen through a second moment. The [old Ferrers stripe lane](./ferrers_zeckendorf_stripe_lanes_20261203/README.md) and [cyclic Paley transport](https://github.com/eliottcassidy2000/math/commit/3afb69639be16dded5097a527b74922312549114) instead aggregate positions into phases or valuation shells. One cannot recover this path simply by replacing all entries of a given separation type by their aggregate totals and forgetting which position pair gave them. Nor does the inverse covariance recover full configurations once the two-point data have been reduced to one seam count. This is a positive order-recovery example in the binary-chord language, not a reduction of Lonely Runner or a claim on the original prime triangle.

```js
const F=[0n,1n];for(let i=2;i<21;i++)F.push(F[i-1]+F[i-2]);
function det(B){
 let A=B.map(r=>r.slice()),last=1n;
 for(let k=0;k<A.length-1;k++){
  const p=A[k][k];if(!p)throw Error("zero pivot");
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const y=p*A[i][j]-A[i][k]*A[k][j];if(y%last)throw Error("nonexact");A[i][j]=y/last;
  }
  last=p;
 }
 return A.at(-1).at(-1);
}
for(let m=1;m<=14;m++){
 const R=Array.from({length:m},()=>Array(m).fill(0n)),s=Array(m).fill(0n);let total=0n;
 for(let x=0;x<1<<m;x++)if(!(x&(x>>1))){
   total++;
   for(let i=0;i<m;i++)if((x>>i)&1){s[i]++;for(let j=0;j<m;j++)if((x>>j)&1)R[i][j]++;}
 }
 if(total!==F[m+2])throw Error("count");
 const G=R.map((row,i)=>row.map((r,j)=>total*r-s[i]*s[j]));
 for(let i=1;i<=m;i++)for(let j=i;j<=m;j++){
   const pred=((j-i)%2?-1n:1n)*F[i]*F[i+1]*F[m-j+1]*F[m-j+2];
   if(G[i-1][j-1]!==pred)throw Error("covariance");
 }
 const v=F.slice(1,m+1).reduce((a,b)=>a*b,1n);
 if(det(G)!==total**BigInt(m-1)*v*v)throw Error("determinant");
}
console.log("covariance and exact determinants verified through 14 digits");
```
