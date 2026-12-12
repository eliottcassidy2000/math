# Bond scores expose adaptive bank discrepancies at linear flip radii

**Proved.** Let m→∞ through arbitrary lengths, r/m→θ∈[0,1/2), p=2m V_r/2^m with V_r the ball volume, and Kp→κ>0. Freeze K uniformly and independently sampled completion roots. There is an explicit score-selected subset of asymptotic fraction α, for every α∈(0,1), with limiting true no-hit probability
```
E exp(−κ q(Z)),   q(z)=Pr(γ z + sqrt(1−γ²) G > b),
γ=(1−2θ)²,   b=Φ^−1(1−α),   Z,G independent standard normals.
```
At γ=1, read q(z)=1_(z>b). The independent binomial phase proxy is exp(−κα). Their gap is strictly positive at every fixed θ<1/2. For θ↑1/2 taken after the large-m limit, the gap of this witness is asymptotic to
```
(κ²/2) exp(−κα) φ(b)² (1−2θ)^4.
```
This extends [the lane-score obstruction](https://github.com/eliottcassidy2000/math/commit/18b6d94262d4c3f966257121f5979a5adce6e6f7) to all dyadic cores and even linear flip radii, for typical random frozen banks and adaptive rectangles only. It is not an all-bank minimax or a full-coverage law.

## 1. The invariant score and the uniform-noise limit

Extend a word x antiperiodically, x_(i+m)=−x_i. Its cyclic bond signs d_i=x_i x_(i+1) (including the seam) are uniform on sign vectors with product −1: the first spin and the bond signs reconstruct the word, giving exactly two preimages. Twisted shifts just rotate bonds. Put S(x)=Σ_i d_i/√m and select a root if S>b. The parity constraint changes the usual independent-sign sum by at most 2/√m under coupling, so the fraction of selected roots tends to α.

A mask M of flipped sites changes bond i by a multiplier a_M(i)=(-1)^(1_M(i)+1_M(i+1)). Draw a uniform mask from the radius-r ball. Its size k satisfies k/m→θ: for θ>0 the binomial volumes are concentrated within o(m) of the outer shell by the ratio of successive binomial coefficients, and θ=0 follows from k≤r.

For fixed ℓ independently sampled masks, write a_j(i) for their multipliers and a_0(i)=1. For any distinct j,l≥1, the averages of a_j and a_j a_l converge in probability to γ and γ², respectively. Conditional on each mask size, the inclusion law on any fixed two or four distinct positions is sampling without replacement from a population with k ones; its probabilities differ by O(1/m) from with-replacement sampling. Thus the conditional means are (1−2k/m)²+O(1/m) for a single mask, and products of these for independent masks. Nonoverlapping bonds have conditional covariance O(1/m) by the same four-position comparison, and only O(m) pairs overlap. Hence the variance of each average tends to zero, establishing the limits.

Given the masks, replace the last parity-constrained bond by an independent sign, moving every score by at most 2/√m. The remaining score vector consists of independent bounded mean-zero summands with conditional covariance entries (1/m)Σ_i a_j(i)a_l(i). Expanding the characteristic function of any fixed linear combination (or applying the bounded-array normal limit) gives a centered Gaussian limit. By the covariance calculation it has the representation
```
(S(X), S(Y_1),…,S(Y_ℓ)) ⇒ (Z, γZ+sqrt(1−γ²)G_1,…,γZ+sqrt(1−γ²)G_ℓ).
```
Here X is a uniform word and Y_j are its noisy versions. If Q_m(X) is the conditional probability that one uniform noisy version has S>b, then E Q_m(X)^ℓ is the probability all ℓ noisy scores exceed b. It converges to E q(Z)^ℓ by the joint limit and the zero Gaussian probability of the boundary. Moments on [0,1] determine convergence against continuous functions by polynomial approximation.

## 2. Typical phase neighborhoods still have almost disjoint volume

For a uniform x, all distinct twisted shifts are at distances at least m/4 with probability 1−o(1), by the bounded-difference estimate for signed shifts from the preceding note. For any two centers at distance j≥m/4, sample Y uniformly in the first ball, using k flips. To also be in the second ball requires at least (j+k−r)/2 hits among the j disagreement sites. With probability 1−e^(−Ω(m)) we have k≥r−ηm for every fixed small η>0, again by the binomial coefficient ratio (and deterministically if r<ηm). Meanwhile the hypergeometric mean number of hits is k j/m≤(θ+o(1))j. Choose η<(1/2−θ)/8; the required number exceeds the mean by a positive multiple of m for large m. Sampling without replacement gives an exponentially small chance for that excess, for example by the bounded-increment martingale exposing the k sampled sites. Thus two such balls intersect in e^(−Ω(m)) of a ball, uniformly at distance at least m/4. This proof does not assume 2r<m/4.

Let h_A(x) be the uniform mass of the twisted radius-r neighborhood lying in the score band. The band is phase-invariant. Hence the sum of its masses contributed by the 2m individual balls is exactly p Q_m(x). The difference from true union mass is bounded by the sum of overlaps, so h_A(x)/p=Q_m(x)+o(1) in L¹ (all terms are bounded by one). Also p→0 exponentially for θ<1/2: the uniform-binomial left tail is exponentially small at any fixed distance below 1/2.

## 3. Frozen bank, proxy and the quartic edge

For a given target x, the annealed no-match probability is (1−h_A(x))^K=e^(−κ h_A(x)/p)+o(1) uniformly. Average over x and use the moment convergence to obtain E e^(−κ q(Z)). Changing just one root changes the frozen target probability by at most 2p, so its variance over the bank is O(Kp²)=o(1). The number of selected roots is (α+o_P(1))K, with independent binomial phase proxy no-hit probability exp(−κα)+o_P(1). Since q is nonconstant for γ>0 and E q=α, Jensen gives a strict gap.

When γ↓0, Gaussian smoothness gives q(Z)=α+γ φ(b)Z+O_(L³)(γ²), by Taylor expansion and finite Gaussian moments. The centered linear term in the exponential has zero expectation; the quadratic term gives (κ²/2)e^(−κα)φ(b)² γ² and the remainder is o(γ²). This proves the displayed quartic turnoff. It does not justify taking θ→1/2 simultaneously with m→∞.

## Archive cues

- [Switching and endpoint parity](https://github.com/eliottcassidy2000/math/commit/ae904975abbc3e14bd7524c3d58f97d1f201f95d): express a switch through changes on its boundary. For a cycle the multiplier from a flip mask is exactly its binary coboundary on bonds.
- [Radial Krawtchouk shell inversion](https://github.com/eliottcassidy2000/math/commit/48be7c804149afd71c28e1853b4beca61d7c81c2): condition first on a fixed-weight exchangeable mask. The bond read sees a degree-two shell moment rather than the degree-one spin multiplier.
- [Odd-cycle seam parity](https://github.com/eliottcassidy2000/math/commit/ed10bb97edeb9337cb0d0a053d9773cff3c8c47e): preserve the parity contribution at the seam when transforming addresses. Here it is the single negative product constraint on the bond signs and does not disappear at finite m.

## Exact finite replay (JavaScript)

```js
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const choose=(n,k)=>{if(k<0||k>n)return 0;let p=1;for(let i=1;i<=k;i++)p=p*(n-i+1)/i;return Math.round(p);};
let actions=0, masks=0, weightCases=0;
for(let m=3;m<=11;m++){
 const M=(1<<m)-1,cs=Array(m+1).fill(0);
 const spin=(x,i)=>i===m?-(2*(x&1)-1):2*((x>>i)&1)-1;
 const score=x=>Array.from({length:m},(_,i)=>spin(x,i)*spin(x,i+1)).reduce((a,b)=>a+b,0);
 for(let x=0;x<=M;x++){
  const T=((x<<1)&M)|(1-((x>>(m-1))&1));
  if(score(T)!==score(x))throw Error([m,x]);
  actions++;
  const k=pc(x), c=Array.from({length:m},(_,i)=>1-2*(((x>>i)^(x>>((i+1)%m)))&1)).reduce((a,b)=>a+b,0);
  cs[k]+=c;masks++;
 }
 for(let k=0;k<=m;k++){
  if(cs[k]*(m-1)!==choose(m,k)*((m-2*k)**2-m))throw Error([m,k]);
  weightCases++;
 }
}
return {actions,masks,weightCases};
```
