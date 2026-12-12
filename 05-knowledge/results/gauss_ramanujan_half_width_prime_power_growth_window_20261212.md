# A half-width growth window for unramified Satake coefficients

**Status:** unconditional local algebra and analysis, not global Ramanujan. This improves the sufficiently-late window in [Shannon's reciprocal endpoint filter](https://github.com/eliottcassidy2000/abstract-structures/commit/23b0c15bdc95d152ff7d05e8bdaf3cefac3f3c62), which in turn uses [Euclid's local coefficient filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/euclid-ramanujan-local-coefficient-filter.md). Their broader point is that a single sparse coefficient can vanish even if there is an off-circle parameter.

Let α be a multiset of n nonzero complex numbers invariant under α↦1/conj(α). Set m=floor(n/2), R=max |α|, and define the local Euler coefficients by H(z)=∑h_j z^j=∏(1−αz)^−1. If R>1, **every sufficiently late block of m consecutive coefficients starting at M contains a coefficient of magnitude at least R^M/(2^(n+1)m)**. The onset bound below depends on n and R, but not on spacing between complex roots or on distinctness. More precisely we only need the count L, with multiplicity, above a separating radial circle.

## A radial gap rather than a root-difference denominator

There are at most m roots outside the unit circle, counting multiplicity. Order their distinct radii with 1 as a left boundary and R as the right; some consecutive gap is at least (R−1)/m. Let T be its midpoint, δ half its length. Let P_+ have the factors with |α|>T, and P_- the remaining factors. Write L=deg(P_+)≤m. On |z|=1/T every factor has modulus at least δ/T.

As P_+ and P_- are coprime, split the rational function into partial fractions **by groups**: H=A/P_++B/P_-, with deg A<L and deg B<deg P_-. The outer-pole part A/P_+ has its poles inside the contour and decays at infinity. At every j≥0 its circle integral against z^(−j−1) vanishes, by expanding the contour to infinity. Thus if h_j=a_j+b_j for the two Taylor series, Cauchy's formula on |z|=1/T gives
```
|b_j| ≤ (T/δ)^n T^j.
```
The inverse Bézout relation is A P_- + B P_+ = 1. At ρ=1/α_max, |ρ|=1/R and therefore |A(ρ)|=1/|P_-(ρ)|≥2^{-(n−L)}. This lower bound uses no smallest root gap or Vandermonde denominator.

Multiply the truncation ∑_(j<M+L)a_j z^j by P_+. It equals A(z) through degree M+L−1. The remaining terms are linear combinations of only a_M,…,a_(M+L−1). At ρ the product vanishes. The coefficients of P_+ in absolute value are at most binom(L,u)R^u, so summing the residual terms gives
```
2^{-(n−L)} ≤ |A(ρ)| ≤ L·2^L R^(−M) max_(M≤j<M+L)|a_j|.
```
Thus the block has an entry of size at least R^M/(2^n L). For example it suffices to assume
```
(R/T)^M ≥ 2^(n+1) L (T/δ)^n T^(L−1).
```
Then the inner-pole contribution is at most half that lower bound on the entire block, proving the result. For a bound depending only on n and R, use δ≥d=(R−1)/(2m), T≤R−d and L≤m in the sufficient condition. The proof covers multiple roots because it never splits roots within a group.

## Sharpness and the exact global obligation

For n=2m take two regular m-gons of reciprocal radii R and R^−1. Then H(z)=1/[(1−R^m z^m)(1−R^−m z^m)], so blocks of m−1 exact zeros occur arbitrarily late. This proves the width cannot be shortened in the even-rank packet model. For n=2m+1 adjoining the root 1 no longer gives an exact zero block. But in the same m−1 slots, with M≡1 mod m and R≥2, the entire block obeys |h_j|≤2R^M/R: sum the two geometric series in the displayed factors and 1/(1−z). Hence in odd rank too no constant independent of R works for the shorter normalized block over all reciprocal packets. This is not a proof the odd-rank width is sharp when R is fixed.

To deduce number-field good-place Ramanujan by this route, one needs **actual bounds at the same place on entire arbitrarily late blocks of m successive prime-power coefficients**, with exponential rate 1 in unitary normalization, or another estimate strong enough to rule out the displayed lower bound for every R>1. An estimate over varying primes, a lone coefficient at each scale, or finitely many leading moments is not such a bound. At ramified and archimedean places this argument does not identify the proper comparison datum. The [signed Toeplitz test](https://github.com/eliottcassidy2000/math/commit/3afeb47403067104b174277a0989396a4052770f) is complementary: it detects escape exactly from the full packet, whereas this proof exhibits where it must show up in a short block.

## Replay of the obstruction families

With R an integer, read the coefficients of H(Rz); these are integers. The following checks the even-rank zero blocks and the odd-rank short-block estimate.

```js
const need=(x,s)=>{if(!x)throw Error(s)};
let zeros=0,small=0;
for(let m=2;m<=13;m++)for(const R of [2n,3n,5n,11n]){
 const K=4*m+2,H=Array(K+1).fill(0n),G=Array(K+1).fill(0n);
 const a=R**BigInt(2*m);
 H[0]=1n;
 for(let j=m;j<=K;j++)H[j]=(a+1n)*H[j-m]-(j>=2*m?a*H[j-2*m]:0n);
 G[0]=1n;for(let j=1;j<=K;j++)G[j]=H[j]+R*G[j-1];
 for(let q=0;q<=3;q++){const M=q*m+1;for(let j=M;j<(q+1)*m;j++){
  need(H[j]===0n,"even ring gap");zeros++;
  need(G[j]*R<=2n*R**BigInt(j+M),"odd ring small normalized block");small++;
 }}
}
console.log({zeros,small});
```
