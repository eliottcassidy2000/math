# Erdős #600 at order 62: a Gram bound with missed pages retained

[The same-order comparison through 61](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) leaves 648 ≤ F₂(62) and F₁(62) ≤ 657. Meanwhile the [0–4 Schläfli-fiber ceiling](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md) rules out improving the 648 witness by changing only those fiber sizes. Here is a necessary condition on the *unrestricted cap-one* competitors.

Write x_v=d(v)/2−10 and L=Σ_v(−x_v)_+. For a 62-vertex cap-one graph the following combinations are impossible:

| Edges | Ruled-out negative charge L |
|---:|---|
| 651 | 0,1,2,3 |
| 654 | 0,1,2,3,4 |
| 657 | 0,1,2,3,4 |

Thus an extremizer at 657 needs at least ten aggregate degree units below degree 20. This is a structure restriction, **not** an exclusion of every graph at any of those edge counts and not a solution to [#600](https://www.erdosproblems.com/600).

## Weighted Gram matrix

Put T=e/3 and b=T−209. In all the cases tested every positive charge is 1. Indeed the neighborhood triangle count from the cited note gives Σ_(u∼v)x_u ≤ T−190−19x_v, and the left side is at least −L. At x_v≥2 the right side is at most T−228≤−9, impossible when L≤4. Let H be the positive set, h=e−620+L, and B its induced adjacency. Write w_v for the sum of absolute negative charges among neighbors of v∈H, and d_H(v) for its degree inside H. The number of old triangles missed by v (neither containing nor meeting v by an edge) is exactly

    δ_v = b − d_H(v) + w_v.

Let M be the symmetric matrix on H given by M_uv=11−codeg(u,v) for distinct nonadjacent u,v and zero otherwise. A nonadjacent high pair can have at most 11 common neighbors, one from each page at u. M_uv counts how many pages through u the other vertex misses. Each missed triangle has at most two high vertices: the sum of degrees on a triangle is at most 64, whereas three highs would give 66. Thus the row sum M_v is at most 2δ_v. The Gram matrix of the full 62-coordinate high-neighborhood vectors is

    11J + 11I − 10B − M.

Hence the symmetric nonnegative matrix C=B+M/10 has zero diagonal and its second eigenvalue is at most 11/10 by the min-max principle on the hyperplane perpendicular to the all-ones vector. Also tr(C³)≥0 and tr(C²)≥2e(B)≥2(11h−T); the last inequality counts high incidences over the T pages with at most two highs per page.

## Perron bound by neighborhood charge

For any high v,

    Σ_(u∼v, u∈H) w_u ≤ 9L − 8w_v.

Indeed a negative charge −a at z contributes at most a if z is adjacent to v (the unique page through that edge), and otherwise contributes at most a(10−a)≤9a from the pages through z. The weight vector F_v=1+γw_v therefore gives

    (CF)_v ≤ d_H(v) + γ(9L−8w_v) + (δ_v/5)(1+γL).

Take a rational λ with (λ−b)(λ+8)≥9L and γ=1/(λ+8). In our cases (1+γL)/5≤1, so the right side increases with d_H(v) after substituting δ_v. Set d_H(v) to its upper bound b+w_v. We obtain (CF)_v≤b+9γL+(1−8γ)w_v≤λF_v. Since F is positive, the Perron eigenvalue is at most λ. The higher common-neighbor budget of the low vertices is retained in w rather than replaced by a maximum-degree bound.

## Signed spectral test

For P(x)=(11/10−x)(x+6)² we have P(λ_i)≥0 for all eigenvalues except possibly the largest. Since tr(C)=0 and C is entrywise nonnegative,
```
Σ_(i≥2) P(λ_i)
 ≤ −(109/10)·2(11h−T)+(396/10)h − P(λ).
```
We used that P decreases on [0,∞) to bound the principal subtraction. The expression on the right is negative for the table above, using the following exact rational λ values in order of L:
```
651: 8, 8.55, 9.06, 9.54
654: 9, 9.52, 10, 10.47, 10.91
657: 10, 10.49, 10.95, 11.40, 11.82
```
This is a contradiction even though most of these hypothetical competitors need not saturate every local count. The weighted correction is what lets the Gram argument still operate outside the equality case. The mechanism is related to the [local-degree charge proof](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md), which used exact saturated neighborhoods to exclude 660. Here the missed-page matrix survives the move to nonsaturation.

## Exact arithmetic check

```js
for(const [e,xs] of [[651,[800,855,906,954]],[654,[900,952,1000,1047,1091]],[657,[1000,1049,1095,1140,1182]]]){
 const T=e/3,b=T-209;
 for(const [L,x] of xs.entries()){
  const h=e-620+L, m=2*(11*h-T);
  if((x-100*b)*(x+800)<90000*L || x+800+100*L>5*(x+800))throw Error("Perron check");
  const sign=1000000*(-109*m+396*h)+10*(x-110)*(x+600)**2;
  if(sign>=0)throw Error("polynomial check");
 }
}
```

**Bounded construction check.** Independently replaying all 13,701,285 assignments of sizes 2,3,4 with total order 62 on the 27-line host reproduces the 648 maximum given by the peer's [spectral proof](https://github.com/eliottcassidy2000/math/blob/2f4d9a917e371bc2724cdbf237f679c91df7a5bf/research/hardy_erdos600_sharp_unequal_81_and_62_lift_ceiling_20261214.md), with 3,240 labeled assignments at equality. This is not used in the unrestricted negative-charge certificate.
