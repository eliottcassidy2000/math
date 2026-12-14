# The triangular Artin norm can reverse three times with precision

The [triangular class-two Artin construction](https://github.com/eliottcassidy2000/math/blob/ebe89b8dbb8ce9933f3cdda200d568031652fb72/research/fermat_artin_optimal_triangular_class_two_unbounded_arity_20261214.md) separates its two faithful transitive carriers X₀ and X_f only on a full r-direction frame. Its full norm acquires more information over Z/p^a than its modular rank does. Here the exact ordering is **one reversal for odd p, and for p=2 with r≤4; three reversals for p=2 with r≥5**. This is unlike the [single reversal for common-image Grassmannian charts](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md). No extra returns or changes of frame are used.

## All rank strata of the triangular coefficient

The original norm probes the additive group E=F_p^r. In the fiber labeled by triangular a of trace zero, it translates the last coordinate by im(a+t), for t=0 or f, respectively. The matrices a+t run over all triangular matrices with trace 0 or 1. Let D_(n,j) be the difference between the numbers of rank-j triangular n×n matrices with trace 0 and trace 1. Then
$$
D_{n,j}=(-1)^j p^{j(j-1)/2}\binom{n}{j}_p.
$$
For a fixed support of s nonzero diagonal positions, the number of allowed off-diagonal fills of each rank does not depend on the nonzero diagonal values: rescale rows to make them all one. The difference in the numbers of such s-tuples summing to zero and one is (−1)^s. An elementary proof uses a recurrence: if zero has count u and each nonzero target has count v, adding a nonzero summand gives next counts (p−1)v and u+(p−2)v, so the difference negates. Thus D is the rank count of zero/one-diagonal triangular arrays with weight (−1) per diagonal one and arbitrary ordinary off-diagonal entries.

Append a last column and its diagonal bit. For a preceding rank j, diagonal zero gives p^j columns preserving rank and p^(n−1)−p^j increasing rank by one. Diagonal one gives p^(n−1) rank-increasing columns with negative weight, canceling the unweighted part of the second count. Therefore
$$
D_{n,j}=p^jD_{n-1,j}-p^{j-1}D_{n-1,j-1}.
$$
Use D_(0,0)=1, with the second term omitted at j=0, and the Gaussian recursion to obtain the formula.

## Integer Smith blocks and the precision signs

A rank-j fiber has p^(r−j) orbits, and its norm on each orbit is p^(r−j) times the all-ones matrix. Thus each orbit contributes one nonzero Smith entry p^(r−j). Let B(z) record the multiplicity differences of these entries, with exponent the p-valuation. The rank formula and finite Gaussian binomial product give
$$
B(z)=\sum_j p^{r-j}D_{r,j}z^{r-j}
=(-1)^r p^{r(r-1)/2}\prod_{i=0}^{r-1}(1-p^{1-i}z).
$$
The difference Δ(a) in base-p log image sizes modulo p^a has generating function
$$
 \sum_{a\ge1}\Delta(a)z^{a-1}=\frac{B(z)}{(1-z)^2},
$$
since a Smith entry of valuation v contributes max(0,a−v) to the image exponent.

Cancel the factor (1−z). Ignoring the common signed factor (−1)^r p^{r(r−1)/2}, let R(z)=∏_(i=1)^(r−2)(1−p^−i z), and let S_n be the sum of the coefficients of R up through degree n, with S_(−1)=0. The normalized difference at precision a=n+1 is S_n−pS_(n−1). At n=0 this is 1. If e_j are the unsigned elementary symmetric coefficients, then e_(j+1)≤e_1 e_j/(j+1), with e_1<1. Hence the alternating partial sums are between 1−e_1 and 1, even after the polynomial has stopped.

- For p≥3 this makes every n≥1 coefficient strictly negative: p(1−e_1)>1.
- For p=2, n=1 is negative. Set u=2^−(r−2). At n=2 the value is e₂−u=(1−6u+2u²)/3, positive exactly for r≥5. This uses e₁=1−u and e₂=(1−u)(1−2u)/3, valid also for the empty product.
- For p=2, n≥3 stays negative. At n=3 use S₃≤S₂ with S₂>0. At n≥4 the monotone alternating bounds give S_n≤S₂ and S_(n−1)≥S₃; since e₃≤e₁e₂/3 and S₂≥e₂, we have 2S₃>S₂. Thus there are no further reversals.

For p=2,r=5 the actual differences at precisions 1 through 5 are **−1024, +1920, −96, +368, +336**; +336 persists at every higher precision. Lower-arity return data still cannot distinguish these two carriers, because the source's intertwiner works for the entire proper projected subgroup, hence for its norm over any coefficient ring. This is a statement about framed finite comparison, not a construction of an absolute shtuka or a new claim about unframed arithmetic returns.

The exact replay enumerates 109,267 triangular matrices and checks 1,656 precision comparisons.

```javascript
function audit(){
 let matrices=0,comparisons=0,examples=[];
 function rank(A,p){
  A=A.map(row=>row.slice()); let k=0;
  for(let j=0;j<A.length;j++){
   const i=A.findIndex((row,i)=>i>=k&&row[j]!==0);
   if(i<0)continue;
   [A[k],A[i]]=[A[i],A[k]];
   for(let l=k+1;l<A.length;l++){
    let x=A[l][j], y=A[k][j];
    for(let m=j;m<A.length;m++) A[l][m]=((y*A[l][m]-x*A[k][m])%p+p)%p;
   }
   k++;
  }
  return k;
 }
 function gaussian(n,k,p){
  let a=1n,b=1n;
  for(let i=0;i<k;i++){a*=p**BigInt(n-i)-1n;b*=p**BigInt(k-i)-1n;}
  return a/b;
 }
 function d(n,j,p){
  return (j%2?-1n:1n)*p**BigInt(j*(j-1)/2)*gaussian(n,j,p);
 }
 for(const [p,n] of [[2,2],[2,3],[2,4],[2,5],[3,3],[3,4],[5,3]]){
  const A=Array.from({length:n},()=>Array(n).fill(0)),s=Array(n+1).fill(0);
  const coords=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)coords.push([i,j]);
  for(let w=0;w<p**coords.length;w++){
   let x=w;
   for(const [i,j] of coords){A[i][j]=x%p;x=Math.floor(x/p);}
   const tr=A.reduce((s,row,i)=>s+row[i],0)%p;
   if(tr<=1)s[rank(A,p)]+=1-2*tr;
   matrices++;
  }
  if(s.some((x,j)=>BigInt(x)!==d(n,j,BigInt(p))))throw Error("rank distribution");
 }
 for(const p of [2n,3n,5n,7n])for(let r=2;r<=24;r++){
  const offsets=[];
  for(let a=1;a<=r+5;a++){
   let v=0n;
   for(let j=0;j<=r;j++)v+=d(r,j,p)*p**BigInt(r-j)*BigInt(Math.max(0,a-r+j));
   const normalized=(r%2?-1n:1n)*v;
   if((normalized>0n)!==(a===1||a===3&&p===2n&&r>=5)||!normalized)
    throw Error("precision sign mismatch");
   if(a<=5)offsets.push(v.toString());
   comparisons++;
  }
  if(p===2n&&(r===2||r===5))examples.push([r,offsets]);
 }
 return {matrices,comparisons,examples};
}
console.log(audit());
```
