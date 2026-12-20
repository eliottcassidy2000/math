# Sharp truncation cost for the optimal nine-ticket overlap bank

Combine [the all-depth gap law](https://github.com/eliottcassidy2000/math/blob/fed57709708bd4bf79f67dfb26ac59c86047db49/research/gilbreath-ferrers-nine-ticket-all-depth-optimum.md) with the [infinite carry law](https://github.com/eliottcassidy2000/math/blob/76e2472783c67c6b1011c0fbc7fdb9c8d880f987/research/gilbreath-ferrers-overlapping-ticket-carry-counterexample.md) for (2,3,4) at r=1/8. Write δ=8^(-h), α=7/9, and L_n=(5/72)8^(-n). At depth h the *entire* gap list in budget units is:

* L_n+δ with multiplicity 2·3^n for 0≤n<h;
* αδ with multiplicity 8^h−3^h;
* δ once, the final interval.

Indeed the nonunit list is the all-depth recurrence after rescaling. There are 8^h distinct points, hence 8^h−1 ordinary intervals, and the nonunit multiplicity sums to 3^h−1. This is a padded carry list **plus a separate unit-gap population**, unlike the separated model.

For a uniform budget let R_h and R_∞ be the finite and infinite downward deficits. Integrating gap lengths squared gives exactly

    E[R_h]−E[R_∞] = (85/162) 8^(−h) − (49/1647) (3/64)^h.

To see it, the infinite gap mass is 2/9 and its squared-gap half-sum is 25/4941. The first h generations retain fractions 1−(3/8)^h and 1−(3/64)^h of those quantities. Expanding each padded square, plus the unit gaps and final interval, gives the formula. Because finite attainable budgets are a subset of the infinite set, coupling by the same uniform budget gives R_h≥R_∞. Therefore the same difference is the exact one-dimensional Wasserstein-1 distance between the deficit laws: the monotone coupling achieves the difference of means, a lower bound for any coupling.

There are also two distinct scales. For every fixed x≥0,

    lim P(R_h/δ > x) = 2/9 + (7/9)(1−x/α)_+.

The nonunit carry gaps contribute 2/9 in the limit (clipping a length by xδ costs only O_x((3/8)^h) altogether); the unit gaps contribute the remaining triangle, and the final interval vanishes. In fact the infinite attainable set lies outside all retained infinite carry holes, while each finite nonunit gap contains a retained infinite hole of length L_n: its endpoints follow the same carry, with the right endpoint unchanged and the left shifted by δ. Thus the scaled finite deficit conditioned on exact infinite representability converges to Uniform[0,7/9]. The finite small gaps outside the infinite attainable set have total length at most the omitted infinite hole mass, O((3/8)^h); the potentially represented part outside finite small gaps has measure of that same order. All comparisons here are in the synthetic spend model.
