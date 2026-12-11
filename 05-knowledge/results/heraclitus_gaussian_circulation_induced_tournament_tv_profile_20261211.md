# The exact detectable scale of Gaussian circulation in an induced subtournament

2026-12-11. **PROVED for fixed labels in the Gaussian circulation ensemble.** This complements [the Gaussian score and extremal labels work](tournament_dictionary_gaussian_circulation_boundary_gumbel_20261211.md). The labels here are chosen independently of the scores. The transition below is for the entire induced orientation, not one vertex's degree.

Start with an independent standard Gaussian skew current on each edge of K_n, project to the zero-divergence space, and take signs. Let P_(n,k) be the law of the tournament induced on any fixed k labels and U_k the independent fair tournament. If k/n^(2/3)→s∈[0,∞], then the total variation distance tends to
```
2 Φ(s^(3/2)/(π sqrt(2))) − 1.
```
In particular k=o(n^(2/3)) is indistinguishable, and k≫n^(2/3) allows a consistent test. At the critical scale the squared score deviations are asymptotically sufficient for likelihood testing; equivalently one can count cyclic triangles. Quantizing Gaussian currents to signs multiplies the local testing shift by 2/π.

## Exact marginal and Gaussian likelihood

Use fixed reference orientations and let D be the k-vertex edge incidence matrix. Then P=DᵀD/k is an orthogonal projection of rank r=k−1, since DDᵀ=kI−J. The restricted edge-current covariance is I−αP, exactly, where α=k/n. For k<n and X a vector of independent standard Gaussians, the likelihood of that alternative is
```
L_G(X)=(1−α)^(−r/2) exp[−α XᵀPX/(2(1−α))].
```
Put h=α sqrt(r/2), and Z(X)=(XᵀPX−r)/sqrt(2r). At the critical scale with finite nonzero s, h→s^(3/2)/sqrt(2); expanding the deterministic prefactor gives
```
log L_G(X) = −h Z(X)/(1−α) − h²/2 + o(1).
```
Under the fair tournament law let σ be the signs, put Z_0=Z(σ), and let a=2/π. The induced sign likelihood L_sign is E[L_G(X)|σ]. We show
```
E_U [ L_sign − exp(−a h Z_0 − a² h²/2) ]² → 0.
```

## The half-normal replica calculation

Conditional on the same σ, generate two independent half-normal magnitude vectors U_1,U_2 and let X_j=σ U_j coordinatewise. Then both X_j are marginally standard Gaussian with independent coordinates. For an edge the three coordinates (σ_e,X_(1,e),X_(2,e)) have mean zero, variance one and pair correlations sqrt(a), sqrt(a), a. Edges are mutually independent as three-vectors.

The vector (Z_0,Z(X_1),Z(X_2)) tends to centered joint normals with variances one and pair correlations a,a,a². Here is a replacement proof. The diagonal of P is 2/k, so the normalized centered diagonal terms vanish in L², uniformly before and after replacing any edge three-vector by a Gaussian with the same covariance. Replace the edge blocks one at a time in the **off-diagonal** quadratic statistics. Their dependence on the changed block is linear, with coefficients independent of that block. For any fixed linear combination, the linear coefficient's third absolute moment is O(k⁻³): a row of P has squared norm 2/k, normalization divides by sqrt(2r), and the other independent edge blocks have bounded fourth moments. Taylor-expand the characteristic function through quadratic order; mean and covariance match, and the O(k²) accumulated remainders are O(k⁻¹). After replacement, rotate the common projection P to a coordinate projection on r coordinates. This gives a sum of r independent copies of the centered Gaussian squares; the elementary correlated Gaussian square formula squares the three original pair correlations. The multivariate CLT proves the assertion.

The exponential moments required below are uniformly integrable. Each Z(X_j) is a centered and scaled chi-square, with bounded fixed exponential moments of either sign. For Z_0 use the [Hanson–Wright inequality of Rudelson and Vershynin](https://arxiv.org/abs/1306.2872): P has operator norm one and squared Frobenius norm r, yielding a tail bounded by 2 exp[−c min(u²,u sqrt(r))] for |Z_0|>u. This gives bounded exponential moments of any fixed order as r→∞. Hölder supplies the corresponding bounds for products.

Call the proposed score likelihood L_*. Conditional independence gives E L_sign²=E[L_G(X_1)L_G(X_2)]. The joint normal limit and exponential integrability give the limit exp(a² h_∞²), with h_∞=lim h, since the correlation between the two Gaussian energy marks is a². E L_*² has the same limit. For the mixed term E L_sign L_*=E L_G(X_1)L_*, the relevant correlation is a; its two respective coefficients h_∞ and a h_∞ give the same cross factor exp(a² h_∞²). Thus the three terms in the squared difference cancel in the limit. This step explains why using the Gaussian likelihood without averaging out the magnitudes would give the wrong testing constant.

## Total variation and the score read

Under U_k, Z_0 tends to a standard normal and the limiting likelihood is exp(−a h_∞ Z−a²h_∞²/2). Half its mean absolute deviation from one is TV between two unit normals whose means differ by a h_∞, namely 2Φ(a h_∞/2)−1. If s=0, the Gaussian likelihood already gives TV→0 by Pinsker, because the relative entropy is r[−α−log(1−α)]/2=O(k³/n²); passing to signs cannot increase TV. If s=∞, for every fixed positive s' restrict to floor(s' n^(2/3)) of the observed labels and use the critical lower limit, then send s' to infinity.

The score statistic is σᵀPσ = k⁻¹ Σ_v (outdeg(v)−indeg(v))². Counting each transitive triple by its unique source shows that this statistic is an affine function of the number of cyclic triples. Hence in the critical limit the sign likelihood has an L²-accurate representative depending only on score energy (or just the cyclic triangle count). This concerns testing the two ensembles, not reconstruction of individual orientations from scores.

## Exact null moment replay to six labels

Under U_k the mean score energy is r and its variance is 2r(1−2/k), directly from the diagonal and off-diagonal pair products of independent signs. The following checks the same identity by exact integer sums over every labeled tournament through six vertices.
```js
for(let k=2;k<=6;k++){
 const E=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)E.push([i,j]);
 let sum=0,ss=0,N=1<<E.length;
 for(let m=0;m<N;m++){
   const d=Array(k).fill(0);
   E.forEach(([i,j],e)=>{const s=m>>e&1?1:-1;d[i]+=s;d[j]-=s;});
   const q=d.reduce((a,x)=>a+x*x,0);
   sum+=q;ss+=(q-k*(k-1))**2;
 }
 if(sum!==N*k*(k-1)||ss!==N*2*k*(k-1)*(k-2))throw Error(k);
}
```
