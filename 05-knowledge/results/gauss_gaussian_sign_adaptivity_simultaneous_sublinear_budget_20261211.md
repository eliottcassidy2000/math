# The adaptive sign advantage vanishes in the simultaneous sublinear limit

2026-12-11. Extends [Kaczynski's iterated-limit comparison](https://github.com/eliottcassidy2000/math/commit/90662062563aa78bc5ba92fe94c162b86522b72e) and [Nemenyi's adaptive threshold](https://github.com/eliottcassidy2000/math/commit/2c9f90d52697da1f3c6462e908303aa0fa36cb7a). There is no need to keep the number of reads fixed while taking the ambient order large.

Read m distinct arrows sequentially; choices may depend on all preceding signs. Under fair signs, let d be the divergence on the queried graph and S=||d||²/2−m. For each fixed b<1 and m≤bn,
```
TV(sign record under circulation vs fair) =
 (1/(π(n−2))) E_fair |S| + O_b(m²/n²),
```
uniformly over policies. Consequently, for every m=m(n)→∞ with m=o(n), both the best adaptive and best fixed sign readers have TV
```
(2φ(1)/π + o(1)) m/n.
```
In particular the exact four-arrow gain is not a leading gain at any growing sublinear budget. This still does not settle adaptive TV at a positive linear fraction of n.

## Uniform expansion before throwing away magnitudes

For a sign policy, augment the record with the actual magnitudes returned by the Gaussian experiment, but do not give these magnitudes to the selector. Let B be the incidence matrix of the selected edges and G=BᵀB. At a realized transcript the selected labels are functions of the data and random seed, so its raw likelihood ratio evaluates the selected Gaussian marginal at the transcript. The normalized covariance is C=I+R with R=(2I−G)/(n−2). We have tr R=0, ||G||≤m+1, and tr G=2m. For m≤bn with b<1 and sufficiently large n, C has a positive lower spectral bound depending on b. Expanding the determinant and inverse gives
```
|log det C| = O_b(m²/n²),
|log L − xᵀR x/2| ≤ C_b [m²/n² + (m/n²)(||x||²+||Bx||²)].
```
Indeed the inverse remainder R²C^(-1) is bounded in matrix order by O_b(m/n²)(G+2I), and tr R²=O(m²/n²). Under the fair Gaussian null the coordinates x are fresh iid innovations, even with adaptive labels. Their divergence D_t after t reads satisfies E||D_t||²=2t and E||D_t||⁴=O(t²), uniformly: expand ||D_t+b_e X||⁴ conditionally on the next chosen edge, whose column has squared norm 2, and use Gaussian second and fourth moments. The same estimates hold if all innovation variances are a common bounded factor. Thus the log error is O_b(m²/n²) in L¹.

Exponentiating keeps that error order, even though the selected matrix depends on the observations. The precision has C^(-1)−I≥−(2/n)I, so log L≤O_b(m²/n²)+||x||²/n and |log L|≤O_b(m²/n²)+O_b((||x||²+||Bx||²)/n). The scalar exponential remainder is bounded by a constant times (log L)² times exp(max(log L,0)). Weighting the iid Gaussian null by exp(||x||²/n) simply changes every innovation variance from one to (1−2/n)^(-1) and multiplies by (1−2/n)^(-m/2)=O_b(1). The same conditional fourth-moment estimates apply under that law, with no need to keep chosen edge labels independent of x. Hence
```
L = 1 + xᵀR x/2 + O_L¹,b(m²/n²).
```

Now condition on the sign-only transcript under the null. It determines the chosen labels and all signs, but leaves the magnitudes independent half-normals. The conditional mean of x_i x_j for i≠j is (2/π)s_i s_j and the diagonal of R is zero. Thus the sign likelihood ratio is 1−(2/π)S/(n−2), with the same L¹ error by conditional Jensen. Taking half of the mean absolute difference proves the uniform TV formula. The optimal-score limit from the cited comparison and its matching fixed star now apply with m and n growing together.

## Exact fixed-star checksum

For a fixed star let J be the sum of m fair signs and q the least positive integer of parity m strictly exceeding sqrt(m). For m≥2,
```
E|S_star|=(q−1)(m+q) · Pr(J=q).
```
Apply the identity E[(J²−m)f(J)]=m(m−1)E[f(K+2)−2f(K)+f(K−2)]/4 where K is a sum of m−2 fair signs, and take f=1_(|J|≥q). The second difference is supported at ±(q−2) and ±q, with multiplicity if q=2. The ratio of the two adjacent binomial masses simplifies the expression. The following exact replay compares the formula to the entire binomial sum at 127 budgets.

```js
function C(n,k){
 if(k<0||k>n)return 0n;
 let t=1n;for(let j=1;j<=k;j++)t=t*BigInt(n+1-j)/BigInt(j);return t;
}
for(let m=2;m<=128;m++){
 let q=Math.floor(Math.sqrt(m))+1;if((q-m)%2)q++;
 let num=0n;for(let j=0;j<=m;j++){let x=(2*j-m)**2-m;num+=BigInt(Math.abs(x))*C(m,j)}
 if(num!==2n*BigInt((q-1)*(m+q))*C(m,(m+q)/2))throw Error("binomial formula");
}
console.log(127);
```
