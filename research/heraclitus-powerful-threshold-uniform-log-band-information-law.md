# Uniform log-band information law for the shared CRT threshold Gaussian

December 22, 2026. Extends the [fixed-threshold Gaussian limit](https://github.com/eliottcassidy2000/math/blob/main/research/powerful-block-fixed-threshold-joint-brownian-law.md) and [Parmenides's gapped two-bank law](https://github.com/eliottcassidy2000/math/blob/ecd79a35d1632e3e829888541b8df87133f20878/research/powerful-threshold-gaussian-gapped-block-information.md). This is a theorem inside the exact limiting Gaussian experiment, not a uniform growing-threshold CLT or an Erdős exponent bound.

Let X_j=jY_(j−1)+T_j, T_j=sum_{a≥j}Y_a, with independent Gaussians of variances I_a=(2a+1)log(1+1/a)−2, and set S_j=sum_{a≥j}I_a, A_j=sum_{1≤a<j}1/I_a, B_j=S_j/j². For any 1≤m<k define
```
G(m,k)=1+B_k(A_k−A_m).
```
The exact determinant of the contiguous bank X_(m+1),...,X_k (m≥1) is
```
det Sigma_(m,k)=G(m,k) * product_(a=m)^(k−1) (a+1)² I_a.
```
Indeed subtract successive weighted X_j to obtain Z_a=X_(a+1)/(a+1)−sum_(j=a+2)^k X_j/[j(j−1)]=Y_a+T_k/k. This upper triangular change of coordinates has determinant product 1/(a+1). The new covariance is diagonal plus the rank-one B_k 11^T, proving the formula.

## All partitions at once

For any ordered integer cut sequence m_0<...<m_s=J, let the banks be the disjoint intervals X_(m_(i−1)+1),...,X_(m_i). Their total correlation (KL divergence from the product of bank marginals) is exactly
```
C = 1/2 [sum_(i=1)^s log G(m_(i−1),m_i) − log G(m_0,J)].
```
All physical coordinate determinant factors cancel. The formula uses no approximate pair summation. If one also includes the early prefix bank X_2,...,X_(m_0), its cross-bank total correlation is instead
```
C_plus = 1/2 [log G(1,m_0)+sum_i log G(m_(i−1),m_i)−log G(1,J)].
```

**Uniform logarithmic-band law:** put f(t)=1/2 log((4−exp(−3t))/3), t_i=log(m_i/m_(i−1)). As m_0→∞,
```
C       = sum_i f(t_i) − f(log(J/m_0)) + O(1/m_0),
C_plus  = sum_i f(t_i)                   + O(1/m_0).
```
The error bound is uniform in J, the number of banks, and ALL partitions into consecutive thresholds, including every-singleton partitions. This is stronger than a fixed-number macroscopic block limit.

Proof: write c=1/6. From the integral I_a=∫_0^1 r(1−r)/(a+r)² dr, I_a=c/a²+O(a^(-3)), 1/I_a=a²/c+O(a), and S_k=c/k+O(k^(-2)). The elementary sum minus integral estimate gives, uniformly 1≤m<k,
```
A_k−A_m=(k³−m³)/(3c)+O((k−m)k),
B_k(A_k−A_m)=(1−(m/k)³)/3+O((k−m)/k²).
```
All logarithm arguments are ≥1. Therefore each log-factor differs from its limiting expression by O((k−m)/k²), and the sum of errors is O(sum_i (1/m_(i−1)−1/m_i))=O(1/m_0). The single whole-bank error is bounded in the same way. Finally G(1,k)=4/3+O(1/k), so the two early-prefix terms cancel to O(1/m_0).

## A sharp geometric spacing law
f is increasing and strictly concave, with f'(0)=1/2 and f(t)→log(4/3)/2 as t→∞. Hence for any s bands between fixed endpoints, the leading cross-bank information is at most s f(log(J/m_0)/s), attained in real log addresses by equal logarithmic gaps. Integer rounding of a geometrically spaced cut sequence gives the same limit whenever the rounded cuts remain strictly increasing and the total rounding error tends to zero. This is an optimal information bound on a specified partition, not an optimal raw estimator claim.

For a fixed ratio R>1 and rounded geometric cut sequence, as J grows along the final cuts with m_0 fixed (discard finitely many repeated initial cuts), the endpoint costs are bounded, the number of bands is log(J/m_0)/log R+O(1), and the exact divergence is
```
C_plus = [log((4−R^(−3))/3)/(2 log R)] log J + O_(R,m_0)(1).
```
The coefficient tends to 1/2 as R↓1, and tends to zero as R→∞. Thus the logarithmic information divergence is a resolution effect: many singletons retain the largest leading coefficient; fixed logarithmic bands retain a ratio-dependent share. With R=2 the information per band is (1/2)log(31/24), the same constant in the half-split law; dividing by log2 gives the exact log-scale coefficient.

## Conditional gap is not a Markov separation
Let early, middle, late be X_2..X_m, X_(m+1)..X_k, X_(k+1)..X_J. The conditional mutual information of early and late given middle is the difference I(early;middle+late)−I(early;middle). The determinant formula gives exactly
```
I(E;L|M)= (1/2) log[G(m,J)G(1,k)/(G(1,J)G(m,k))].
```
For m/J→α, k/J→β, 0<α≤β≤1, the limit is
```
(1/2) log[(4−α³)/(4−(α/β)³)].
```
It is strictly positive when β<1. Contiguous observed middle thresholds are not a Markov separator, even though each interface uses only one independent Gaussian tail channel.

## Exact algebra replay
We checked the determinant cancellation on 2,550 integer-variance fixtures (five variance arrays for each J=3..10, all interval partitions from threshold 2). The tail variance at J was an independent positive integer. Bareiss determinants and reduced rational products agreed exactly. The arbitrary positive variances check the algebra, not a numerical estimate of I_a.

```js
function det(M){let A=M.map(x=>x.slice()),n=A.length,t=1n;for(let k=0;k<n-1;k++){let p=A[k][k];if(!p)throw Error("bad pivot");for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/t;t=p;}return A[n-1][n-1]}
const gcd=(a,b)=>b?gcd(b,a%b):a,F=(a,b=1n)=>{let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
let checks=0;
for(let J=3;J<=10;J++)for(let seed=0;seed<5;seed++){
 let I=Array.from({length:J},(_,a)=>BigInt(1+(a*7+seed*11+a*seed)%13)),S=Array(J+1).fill(0n);S[J]=BigInt(seed+1);for(let a=J-1;a>=1;a--)S[a]=S[a+1]+I[a];let A=[F(0n),F(0n)];for(let j=2;j<=J;j++)A[j]=add(A[j-1],F(1n,I[j-1]));
 let cov=(m,k)=>Array.from({length:k-m},(_,i)=>Array.from({length:k-m},(_,j)=>{let x=m+1+Math.min(i,j),y=m+1+Math.max(i,j);return (x===y?BigInt(y*y):BigInt(y))*I[y-1]+S[y]}));
 let g=(m,k)=>add(F(1n),mul(F(S[k],BigInt(k*k)),F(A[k][0]*A[m][1]-A[m][0]*A[k][1],A[k][1]*A[m][1])));
 for(let mask=0;mask<(1<<(J-2));mask++){let cuts=[1];for(let j=2;j<J;j++)if(mask>>(j-2)&1)cuts.push(j);cuts.push(J);let product=1n,rat=F(1n);for(let i=1;i<cuts.length;i++){product*=det(cov(cuts[i-1],cuts[i]));rat=mul(rat,g(cuts[i-1],cuts[i]))}rat=div(rat,g(1,J));let trueRat=F(product,det(cov(1,J)));if(rat[0]!==trueRat[0]||rat[1]!==trueRat[1])throw Error("bad");checks++}
}
console.log(checks);
```

## Three archive crosswalks
* [Shrinking logarithmic Pell height bands](https://github.com/eliottcassidy2000/math/commit/acb666b99864ce415d3537fee7b8bc94baf3fa69): the exact index-to-height calibration separates a log-band count from the raw integer window. The analogous scale choice here is at the information level, not a transfer of Pell witnesses.
* [Backward record spacing modes](https://github.com/eliottcassidy2000/math/commit/853291b17c244a3a466b1c0ef905ccedc3b1797c): entrance and exit factors telescope despite dependent successive records. Here triangular determinants cancel all physical coordinate factors exactly despite dependent banks.
* [Periodic Gilbreath wedge overlap ledger](https://github.com/eliottcassidy2000/math/commit/c6cdb847c37b454190755d0cc72e413852d486aa): a forced overlap toll at each multiplicatively spaced cut gives an exact logarithmic coefficient. Our coefficient is instead f(log R) per log-scale cut, with a concavity-based optimal equal-log partition.

This extends Euclid's sparse terminal estimator and Riemann's total correlation beyond two banks. The missing arithmetic step remains a uniform finite-block law or a genuine pointwise extremal argument for #367/#935; these Gaussian identities alone do not supply either.
