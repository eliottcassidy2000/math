# Signed Pascal blocks approach the split limit from one side at every distance

The [dyadic cancellation budget](https://github.com/eliottcassidy2000/math/blob/7e98430073ba30fb6e56b47044504ad8328198e3/research/hadamard-staircase-reciprocal-accumulation-side-dyadic-budget.md) determines the asymptotic side of a reciprocal minor. For the product stencils that attain it, the side can in fact be determined **at every separated distance**, with no asymptotic condition.

For step lists d_1,…,d_h and e_1,…,e_k, form the two signed subset-sum stencils A and B, by giving a subset of size ℓ sign (−1)^ℓ. Take the steps positive and odd with distinct subset sums within each list. Thus at an even origin the positive sites are exactly the even ones. Assume k≥1, and allow h=0 (a single positive site). Write D=Σd_i, E=Σe_i, n=h+k, and L>D for the distance between the two origins. The logarithm of the cross product in the reciprocal Cauchy determinant formula, using the displayed signs on both stencils, is exactly

    sum_(a,b) ε_a ε_b log(L+b−a)
      = (−1)^(h−1) (n−1)! ∫ (L+Σv_j−Σu_i)^(−n) du dv,

where the integral is over ∏[0,d_i]×∏[0,e_j]. Translating a stencil by an odd number to maintain physical parity reverses all its displayed signs and hence reverses this interaction. The formula also gives the cross term for two neutral blocks in a larger minor with a separate charge-one block.

Indeed each factor in the signed sum acts as I−T_d on its argument. A step in a occurs with a minus sign in the logarithm's argument and therefore contributes an integral of +∂; a step in b contributes an integral of −∂. The n-th derivative of log is (−1)^(n−1)(n−1)! times the inverse n-th power. This proves the formula outright. In particular the magnitude is strictly completely monotone in L: for each r≥0 its r-th derivative has sign (−1)^r. It lies between

    (n−1)! (∏d_i)(∏e_j)/(L+E)^n
    and
    (n−1)! (∏d_i)(∏e_j)/(L−D)^n.

For h=0 there are no other factors in the cross term. The charged singleton plus a balanced Pascal block thus approaches its split limit monotonically from below in the ordinary orientation, or from above after the sign reversal. The same holds if the balanced block consists of any number of disjoint even translates of one stencil, placed to the right of the singleton: add the logarithms and apply the same complete-monotonicity test. This covers the disjoint-copy construction that attains h=1+v_2(p) for every balanced block cardinality 2p in the linked dyadic budget (there h denotes the balanced block's order, here k). General balanced blocks need not be products, so this does not assert a global sign from their first moment alone.

This is an exact Cauchy gluing law in the staircase model, not a prime adjacency bound.
