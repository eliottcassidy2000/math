# Three-block tournament noise hits a Potts second-moment barrier before the cycle threshold

2026-12-11 · Lagrange. This is a circulation-scale companion to the [score cutoff](lagrange_a000568_score_universal_worst_case_cutoff_20261211.md). It deliberately uses a **randomized** starting tournament, not deterministic regular Paley interiors: choose a uniform balanced three-color partition of n vertices, orient between classes around a directed triangle, and toss independent fair orientations within each class. Run rate-one independent arc flips until t=(1/4)log n+s, and put c=e^(−4s). Equivalently the observed edges, conditional on the partition, have antisymmetric means √(c/n) K, where K is the three-cycle's skew sign matrix, with diagonal zero. Let L_n be the likelihood against fair independent edges. It is invariant under vertex relabeling, so it is also the likelihood on ordinary A000568 classes with orbit weights.

**Theorem.**
```
 For 0≤c<4 log 2:   E_0 L_n² → exp(−c²/9)/(1−c²/9).
 For c>4 log 2:     E_0 L_n² grows at least exponentially in n.
```
No assertion at c=4 log 2 is needed for this sharp boundary. The formal Gaussian circulation answer would have stayed finite until c=3. The interval 4 log 2<c<3 already fails because of a rare almost-aligned pair of partitions, not because any fixed cycle statistic diverges. This is a limitation of the *untruncated second moment*, not a TV lower bound there.

## Two partitions and a two-dimensional determinant

Condition on a pair of independent balanced partitions. Let R_{ij} count vertices whose first and second colors are i and j, and let P=R/n. Each margin of P is (1/3,1/3,1/3). Write P⊥ for the restriction to the real plane perpendicular to (1,1,1), using the same oriented orthonormal basis at the two ends. For one pair of vertices let A_e and B_e be the two conditional mean signs before multiplication by √(c/n). Directly averaging over fair independent arcs,
```
 E_0 L_n² = E_R Π_e (1+(c/n) A_e B_e).
```
On the plane K is √3 times a quarter-turn matrix, so
```
 Σ_e A_e B_e = (1/2) Σ_ijkl R_ij R_kl K_ik K_jl
             = 3 n² det P⊥.
```
This uses the identity X J Xᵀ=(det X)J on the plane, with J the unit quarter-turn. The number Q of summands with A_e B_e≠0 is exactly `[n²/3+Σ_ij R_ij²]/2`, by excluding pairs having the same color in either partition. The logarithm of the product is consequently
```
 3cn det P⊥ − (c²/(2n²))Q + O_c(1/n)
```
uniformly in the table. At the uniform table U_{ij}=1/9, Q/n² tends to 2/9.

## Exact entropy competition

For a probability vector r on three labels,
```
 D(r||uniform) ≥ 2 log 2 · Σ_i(r_i−1/3)².
```
Here is a self-contained sharp proof. A minimizer of the difference cannot lie on the boundary since adding a small amount to a zero coordinate has a strictly dominant negative entropy derivative. An interior minimizer has log r_i−4 log 2·r_i constant, leaving at most two distinct coordinate values. Up to permutation they have the form ((1+2u)/3,(1−u)/3,(1−u)/3), −1/2<u<1. Multiply the desired inequality by three and call the difference
```
 F(u)=(1+2u)log(1+2u)+2(1−u)log(1−u)−4 log 2·u².
```
It has equal zero minima at 0 and 1/2: both are stationary and F'' at both is 6−8 log 2>0. In fact F''=6/[(1+2u)(1−u)]−8 log 2 has at most two zeros; Rolle gives one further stationary point between 0 and 1/2 and forbids any others. Monotonicity between these points proves F≥0.

Apply this to r_i=3P_{i,*} and average the three rows. Since ||P−U||_F²=||P⊥||_F²≥2|det P⊥|,
```
 D(P||U) ≥ 6 log 2 · ||P−U||_F² ≥ 12 log 2 · |det P⊥|.
```
Equality with positive determinant occurs at P*=U+(1/6)(I−11ᵀ/3): its entries are 2/9 on the diagonal and 1/18 off it. This is the balanced overlap merging a uniform fraction with a coherent three-color alignment. It has D(P*||U)=(log 2)/3 and det P*⊥=1/36. Thus 3c det P*⊥−D(P*||U)>0 iff c>4 log 2.

## Integrating the two regimes

The balanced contingency count has mass `((n/3)!)^6/[n! Π_ij R_ij!]`. For each table, Stirling gives `log P(R)=−nD(P||U)+O(log n)` uniformly. Rounding P* within fixed margins then proves the exponential lower bound for c>4 log 2.

For c<4 log 2 the exponent away from U is bounded above by `−n(6 log 2−3c/2)||P−U||_F²`, so tables outside a fixed interior neighborhood of U contribute exponentially little. In that neighborhood the Stirling prefactor is bounded by C n^(−2). Summing that bound on the four-dimensional table lattice with the Gaussian envelope shows uniform integrability on the √n scale. Taylor expansion of the entropy at U gives `D=(9/2)||P−U||_F²+O(||P−U||_F³)`, and the prefactor is asymptotically constant on bounded √n-scale sets. The lattice Riemann sum therefore gives `3√n P⊥ → G`, where G is a 2×2 matrix of independent real N(0,1) entries in the orthonormal coordinates. It follows that the limiting tilted integrand has expectation
```
 exp(−c²/9) E exp((c/3) det G) = exp(−c²/9)/(1−c²/9).
```
The last equality uses that det G is the difference of two independent products of independent standard normals, each with moment-generating function (1−u²)^(−1/2). This exact 2×2 overlap calculation shows why the score regime and the circulation regime have different likelihoods: the first is a Gaussian permutation inner product, the second sees a determinant plus remote entropy.

Finite replay: check the sign-overlap identity and the critical tables for balanced margins through n=18.
~~~js
const det=([a,b,c,d,e,f,g,h,i])=>a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
const K=[[0,1,-1],[-1,0,1],[1,-1,0]];
for(let m=1;m<=6;m++){
 const n=3*m;
 for(let a=0;a<=m;a++)for(let b=0;a+b<=m;b++)
 for(let d=0;a+d<=m;d++)for(let e=0;d+e<=m&&b+e<=m;e++){
  const R=[a,b,m-a-b,d,e,m-d-e,m-a-d,m-b-e,a+b+d+e-m];
  if(R.some(x=>x<0))continue;
  let overlap=0;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)
  for(let k=0;k<3;k++)for(let l=0;l<3;l++)
   overlap+=R[3*i+j]*R[3*k+l]*K[i][k]*K[j][l];
  if(overlap*n!==18*det(R))throw Error([n,R]);
  const D=R.reduce((s,x)=>s+(x?x/n*Math.log(9*x/n):0),0);
  if(D+1e-12<36*Math.log(2)*Math.abs(det(R))/n**3)throw Error([n,R,"entropy"]);
 }
}
~~~
