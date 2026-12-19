# Proper probability charts: an exact padding test and a sharp TV obstruction

The [odd-filtration rank construction](https://github.com/eliottcassidy2000/math/blob/d548aa0ca39742172345498978779d1c4fee45c8/research/absolute-shtuka-odd-filtration-gluing-every-proper-chart-passes.md) distinguishes consistent proper charts from a global pair-rank law. One all-low direction can repair *pair feasibility*. In the same examples it cannot repair the prescribed proper charts, no matter how much padding is allowed. Their distance to extension is computable exactly. This is a theorem about finite binary probability laws in the elementary rank model, not the Gaussian family or the formal absolute-shtuka source.

## General interval test

Suppose every (n−1)-chart has the same exchangeable law, written as mass w_j **per labelled atom** with j high entries. The compatible joint law, if one exists, can be averaged over all permutations; write x_j for its mass per labelled atom with j high entries. The full extension test is
```
x_j+x_(j+1)=w_j  (0<=j<n),   all x_j>=0.
```
Necessity is by deleting a bit and summing its two values. Sufficiency follows by putting these masses on the n-cube; normalization is automatic by summing any one chart. In particular, let x_1=t and recurse x_(j+1)=w_j−x_j for j>=1. Nonnegativity of x_1,...,x_n cuts out an interval [L,U], possibly empty. Since x_0=w_0−t, the full law exists iff this interval meets (−infinity,w_0].

Use unnormalized charts to pad by c all-low mass and normalize after gluing. Only w_0 changes, to w_0+c, so optimal padding is max(0,L−w_0) if [L,U] is nonempty, and no finite padding works otherwise. In the odd-filtration examples with n=2h+1>=5, the proper-chart support is at weights 0,h,2h with positive mass at h. Thus w_(h−1)=w_(h+1)=0 but w_h>0. The two zero equations force x_h=x_(h+1)=0, contradicting w_h>0. All-low padding leaves these three tests unchanged.

## Exact distance to a globally consistent family

Write r for the **total** probability of weight h in the proper chart, and e_-,e_+ for weights 0 and 2h (sum 1−r). Then the minimum, over all global probability laws P, of the worst total-variation distance between a prescribed chart and the corresponding marginal of P is
```
r h/(2h+1).
```
By averaging P over permutations, the worst marginal distance cannot increase, by convexity of total variation. Thus it suffices to choose a global load K followed by a uniform subset of that size; the chart distance is then exactly the total variation of its load distribution. Let c be the global mass at K in {h,h+1}. These loads give chart load h with probability (h+1)/(2h+1)=lambda, and cannot give either target extreme because h>=2. All other global loads give chart load h with probability zero. Hence total overlap of the two chart distributions is at most
```
min(1−r,1−c)+lambda*c <= 1−r+lambda*r.
```
The two ranges c<=r and c>=r give the last inequality directly. Equality is attained by the global loads 0,h,n with weights e_-,r,e_+, respectively. This also proves the distance formula if the endpoint masses are unequal.

For example, at n=5 the rank-26 construction has r=12/13, so the exact distance is 24/65. The added all-low direction that repairs the pair moments reduces the full-chart distance to 16/45, not to zero. In general adding m all-low dimensions changes r to rD/(D+m), hence multiplies the TV obstruction by D/(D+m). This separates approximate agreement of prescribed charts from merely finding some new law with matching pair moments, and from [common adapted-basis splitting](https://github.com/eliottcassidy2000/math/blob/df4401c07421cbf5504f260168edb768dc402cc7/research/absolute-shtuka-binary-filtration-link-sum-certificate.md).
