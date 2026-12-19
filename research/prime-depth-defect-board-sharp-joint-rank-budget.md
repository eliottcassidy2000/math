# Exact rank needed for independent prime-by-depth defect digits

The [finite extension register](https://github.com/eliottcassidy2000/math/blob/1dc720d091604e30ccb6a1acfdf8ddf69f35562c/research/dvr-pullback-defect-one-extension-register-all-precisions.md) describes a fixed pair of maps. Here is a sharp size constraint on a family of boards: how much joint rank pays for individually addressable scalar-defect changes at many primes and depths?

For each prime p and positive integer t in a finite board, prescribe a nonnegative capacity k_(p,t). We want integral matrices F,G whose separate lists (for F and G restricted to ker F) and joint determinant remain fixed, so their joint clipped defect can be lowered from the clean value by **any** independently specified amount d_(p,t) from 0 to k_(p,t), with no changes at *any other depth*. The optimal joint rank is
```
2 max_p sum_t k_(p,t).
```
This counts rank, not entries or bit length. In particular there is no rank charge for simply adding more primes if they have the same local capacity.

## Lower bound: each isolated deficit consumes two pivots

For a local joint Smith list (e_i), its clipped length is L(h)=Σ min(h,e_i). The multiplicity of a positive exponent t is the drop of its discrete slope:
`n_t=2L(t)−L(t−1)−L(t+1)`.
Lowering only L(t) by k while fixing both neighbors reduces n_t by 2k. The clean joint list must therefore have at least 2k_(p,t) pivots at each named exponent t, including when cells are adjacent: the family contains the board varying just this one cell. Summing over t and then maximizing over p proves the bound. This argument needs no particular block form and uses the stated condition that unmarked depths remain fixed.

## Construction: reuse two-axis slots across primes

Let R=max_p Σ_t k_(p,t). At each prime allocate its t-cells to k_(p,t) distinct slots of the same global list of R slots. Allow the local depth t_(p,j) at slot j to differ from prime to prime; set it to 0 if unused. For each slot put
`a_j=∏_p p^(t_(p,j))`.
Use F_j(x,y)=a_j x and G_j(x,y)=c_j x+a_j y. To lower the defect by d_(p,t), choose that many of the slots allocated to (p,t), and divide c_j=a_j by p at each selected prime for each slot. These are integral because a marked local depth is positive. Local exponents in a selected slot change from (t,t) to (t−1,t+1), and at an unselected slot stay (t,t). Direct sums give every desired board. Both separate Smith lists and the joint determinant (the product of the a_j²) are independent of the choices. No prime outside the finite board can change.

Example: two independent depths at one prime and three at another with unit capacities use rank six, not ten or the rank of the union of the depth labels. The rank lower bound uses the curvature of the clipped-length profile; the upper bound reuses the same physical slots by putting different valuations on the same integer multiplier. This is an ordinary lattice calibration result, not cross-prime Frobenius descent.

## Signed capacities and a simultaneous sharp determinant budget

Allow each loss d_(p,t) to vary independently in [-L_(p,t), U_(p,t)]. With all unspecified depths unchanged, the least joint rank is
`2 max_p Σ_t (L_(p,t)+U_(p,t))`,
and the least possible determinant valuation at each p is
`2 Σ_t t (L_(p,t)+U_(p,t))`.
One integer fixture simultaneously attains every one of these bounds (even at primes with unequal capacity). The local minimum determinant also forces the entire positive-exponent multiplicity list of the baseline. At a rank-saturating prime it forces the count at exponent zero too.

In fact write n_t for the baseline multiplicity at positive t. Since n'_t=n_t−2d_t+d_(t−1)+d_(t+1), independent choices imply
`n_t ≥ 2U_t + L_(t−1)+L_(t+1)`, with L_0=0.
The number of unit exponents is the joint rank less L_profile(1), so n_0≥L_1. Sum these inequalities to pay for rank and sum them with weights t to pay for the determinant. A term L_t costs one pivot at each adjacent exponent t±1, with weighted price 2t even at t=1 (the first is a unit). A term U_t pays for two pivots at t. Nonnegative excess in any positive-exponent multiplicity would strictly raise the valuation.

For attainment simply allocate L_t+U_t original two-axis slots at each cell. At the *baseline*, switch exactly L_t of them from (t,t) to (t−1,t+1). For desired d_t switch L_t+d_t instead. The prime-dependent slot allocation is exactly the one above. Padding at a smaller prime uses only unit pivots. Thus the inequalities identify the least integral curvature profile rather than just bounding a scalar query count. The [independently obtained one-sided rank bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ab3ab371bec9625af705d0ba76ba9adf936d1266/research/weil-pullback-prime-depth-audit-minimum-realization-rank.md) gives the same result when every L_t is zero.
