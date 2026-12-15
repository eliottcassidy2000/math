# Pooling ports: exact information budgets for calibration and reinforcement

The [calibrated critical law](https://github.com/eliottcassidy2000/abstract-structures/blob/1fdaae1729c1b2ab1cbf8e4871cc43013b1e9e6a/marked-matching-walk/calibrated-port-null-gaussian-gap.md) separates a wrong initial proportion from true reinforcement. Here is what survives after pooling the q component labels into r named bins. Bins may have widely different numbers of components; individual sizes still satisfy the [critical assumptions](https://github.com/eliottcassidy2000/math/blob/53c470a64fad861eb1fa5226153534c1c73cd1f4/research/reconnection-critical-gaussian-tv-unequal-blocks.md), including mean size /√q→c>0.

For bin g write P_g=sum p_i of its component-size shares and h_g for the number of labels pooled there. Assume
```
r/q → γ,       (1/q²) sum_g h_g²/P_g → θ.
```
H is the physical independent baseline; J is independent with the calibrated initial proportions; R is the reinforced law. In terms of G(v)=2Φ(√v/2)−1 their *pooled whole-word* distances converge to
```
TV(H,J) → G((θ−1)/(9c²)),
TV(J,R) → G(γ/(18c²)),
TV(H,R) → G((θ−1+γ/2)/(9c²)).
```
Thus retaining a fraction γ of the labels in distinct bins retains exactly a fraction γ of the reinforcement score variance, **independently of which labels were grouped**. All calibration information can survive in far fewer bins if sizes repeat: group only labels with identical sizes. Such pooling then erases most reinforcement evidence when r=o(q), even though it does not erase calibration evidence.

## Proof in the pooled marked frame

The group Pólya law is exact, not an approximation: limits of conditional group probabilities use the counts already drawn in the group, with initial weights βP_g−h_g, β=3 sum s_i. Compared to H the iid J proportions are (βP_g−h_g)/(β−q). Under H and k=q−2 draws, put
```
A=−sum_{t≤k}(h_{X_t}/P_{X_t}−q),
B=sum_{t<u}(1_{X_t=X_u}/P_{X_t}−1).
```
Exactly E[A]=E[B]=Cov(A,B)=0, Var(A)=k(sum h_g²/P_g−q²), Var(B)=binom(k,2)(r−1). The second kernel is conditionally centered on either draw. The pooled log likelihoods have expansions
```
log(dJ/dH) = A/β − Var(A)/(2β²) + o_P(1),
log(dR/dH) = (A+B)/β − (Var(A)+Var(B))/(2β²) + o_P(1).
```
Indeed replace the unpooled shift 1 by h_g in each numerator term of the earlier product expansion. The quadratic numerator now uses
```
 sum_{j=0}^{N_g−1}(j−h_g)^2
   = 2 binom(N_g,3)+(1−2h_g)binom(N_g,2)+h_g²N_g.
```
Taking expectations and subtracting the denominator term with shift q gives exactly Var(A)+Var(B). For the calibrated iid law the analogous quadratic mean is just Var(A). These estimates remain valid despite potentially large bins: P_g≥c₀/q and h_g≤CqP_g for constants. Uniformly in g and t≤k, raw occupancy moments `E[N_(g,t)^j]≤C_j(qP_g)^j` for fixed j; this follows by expanding powers into binomial factorial moments and qP_g is bounded below. Even with one or two conditioned draws in that bin the same bound holds, with a different constant. Hence total expected cubic error is
```
 O( sum_g (qP_g)^4/(β³ P_g³) + q⁴/β³ ) = O(q^(-1/2)).
```
Replacing one iid draw affects at most two quadratic numerator terms by O(q²) in L² norm, by the same moments after fixing the affected labels. Their variance is O(q^5), giving concentration after division by β². The iid J expansion is simpler and obeys the same bounds.

For any fixed combination of A,B, its martingale increment at label X is the corresponding combination of −(h_X/P_X−q) and N_(X,t)/P_X−t. Fourth moments are O(q⁴); replacing a past draw changes each later conditional second moment in L² norm by O(q), from the square-difference on the two affected bins. Thus the accumulated conditional variance concentrates as in the [critical martingale proof](https://github.com/eliottcassidy2000/math/blob/53c470a64fad861eb1fa5226153534c1c73cd1f4/research/reconnection-critical-gaussian-tv-unequal-blocks.md). The martingale CLT gives a joint Gaussian limit of (A,B)/β with independent coordinates, variances (θ−1)/(9c²) and γ/(18c²); zero-variance terms follow directly by second moments. The limiting densities of J and R relative to H are consequently U and U·V for independent mean-one lognormals. The two exact likelihood ratios are uniformly integrable because the limiting densities still have mean one. Taking half-L¹ gives the three claimed formulas, including the calibrated one via E[U|V−1|]=E|V−1|.

## Optimal bins for the calibration part

At a fixed number of bins, the reinforcement variance is already fixed. The calibration variance is largest when sum h_g²/P_g is largest. Its loss relative to retaining all labels is exactly
```
 sum_i 1/p_i − sum_g h_g²/P_g
   = sum_g sum_(i in g) p_i (1/p_i − h_g/P_g)^2.
```
So the optimal pooling for calibration is exactly weighted one-dimensional least-squares clustering of 1/p_i with weights p_i. There is an optimal partition into contiguous intervals after sorting by component size: fix centroids of an optimal configuration, assign each scalar to its nearest centroid, then update the means; this cannot increase the objective. If an interval ends up empty, split a nonempty interval without raising the cost until there are the required number. Equality of calibration strength before and after pooling occurs precisely for bins homogeneous in p_i. In the equal-size setting θ=1 for every partition, so an asymptotically vanishing fraction of bins erases the whole calibrated distinction. This is a read-budget result, not a bound on how likely the fixed cut sizes are.

Archive parallels: [the 64-phase Boolean switch chart](https://github.com/eliottcassidy2000/math/commit/78fa8b96e4e60480c5ee29c451212c70ac40a9b2) has distinct subcodes with the same common kernel; [the joint-cut norm sign ledger](https://github.com/eliottcassidy2000/math/commit/b024f8ea48c680cdd64e70364c6a49b6fd0df900) is a case where a residue character is sufficient only for its specified obstruction; [the literal F=U+S shore law](https://github.com/eliottcassidy2000/math/commit/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93) shows how a retained partition specifies the available coarse reports without recovering the partners.
