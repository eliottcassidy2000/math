# Joint load variance for the two projective resolutions and the Steiner points

This is conditional on Moore-57 and the [114-site equality case for two perfect colorings](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md). In the 2,793-antiflag seam, **at most 343 antiflags have zero same-color Steiner load**. At equality the nonzero load multiset must be exactly 1,400 threes and 1,050 fours. More importantly, the two named resolutions and the 343 outside points draw from **one** squared-variance budget; the exact bilinear contact term records the plane incidence between the two sets of labels.

## Data and the zero-load bound

Use the [signed seam ledger](https://github.com/eliottcassidy2000/math/blob/c8a1b3a94e953e260b35a001855eaec1e82f79a7/research/littlewood-moore57-projective-antiflag-local-cycle-and-signed-ledger.md). Write f for the signs on the antiflags, z for the signs on the 343 Steiner points, and B for antiflag-to-point-of-Steiner-design incidence. The load is ℓ=|u| where u=(7f+Bz)/2, so u_i=f_iℓ_i and ℓ_i counts the seven incident Steiner points having the same sign. The two signed masses of ℓ are 4,200 each, and Σℓ²=29,400. For each positive integer load k, (k−3)(k−4)≥0, hence k²≥7k−12. Applying this on the m nonzero positions gives 29,400≥7·8,400−12m, so m≥2,450. Equality forces every surviving load to be three or four; the total load fixes the stated multiplicities.

## Exact coupled variance inequality

Let C,D be the antiflag incidence matrices to the two projective label sets, and N the projective point-line incidence. Let μ_p and ν_l be the totals of the *positive-sign* loads in the point and line classes. Let ρ_s be the corresponding positive-load total among the 57 blocks through a Steiner point s. By the resolution identities, Cᵀu=Dᵀu=Bᵀu=0: for example Cᵀf=1 and CᵀBz=−7 on each class; for B use Bᵀf=1−8z and BᵀB=56I+J. Thus these same totals are also the negative-sign load totals in each named class and at each Steiner point. Use centered arrays
```
a=2(μ−4200/57),  b=2(ν−4200/57),  c=2(ρ−29400/343),
Q=Σ_{antiflag i with f_i=+1} ℓ_i².
```
Then the joint inequality is
```
[49(||a||²+||b||²)+2 aᵀ N b] / 2394
  + ||c||²/56 + (Q−14700)²/7350
  ≤ 29400 − 8400²/2793 = 78600/19.
```
The sign of aᵀ N b cannot be discarded when checking a specific pair of named load arrays.

To prove it, project the *same* centered load vector ℓ−8400/2793 onto three mutually orthogonal spaces:
1. The joint centered column space of C,D. The Gram matrix there has diagonal blocks 49I and off-diagonals −N,−Nᵀ, since CᵀD=J−N. The centered identity NNᵀ=NᵀN=7I gives inverse (1/2394) times the matrix with diagonal blocks 49I and off-diagonals +N,+Nᵀ. This yields the first term.
2. The centered column space of B, orthogonal to both projective label spaces since CᵀB=DᵀB=J. Its Gram matrix is 56I there, giving the second term.
3. The line spanned by u, orthogonal to all three incidence spaces as above. Its squared correlation with ℓ is (2Q−29400)², giving the last term after division by ||u||²=29400.

Sum the squared norms of the three projections and compare with the squared norm of the centered load vector. The arithmetic 29400−8400²/2793 is exactly 78600/19.

## Integer histogram screening

The 168 positive Steiner points have Σρ_s=Q: a positive antiflag contributes its load at exactly that many positive points. The 175 negative points have Σρ_s=29400−Q. For m integer entries of fixed sum S, their least square sum is (m−r)q²+r(q+1)² with S=mq+r. This gives an immediate exact lower bound for the Steiner-point penalty in the inequality, without knowing the individual ρ_s.

As examples, the elementary sign-specific square-sum bounds are 12450≤Q≤16416. At the two endpoints the joint inequality leaves less than 277 and 345, respectively, for the full named projective-label term. In particular a proposed endpoint histogram with strong imbalance in both resolutions can be rejected even if the marginal class counts are individually feasible. These are constraints, not realizations or an exclusion of the equality seam.
