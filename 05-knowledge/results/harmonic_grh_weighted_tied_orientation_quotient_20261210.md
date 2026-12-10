# Contract admissible finite-conductor ties before balancing orientations

December 10, 2026. [Shannon's fixed-conductor 21-versus-23 theorem](grh_three_axis_balanced_fixed_conductor_21_or_23_20261210.md) isolates a tied pair; [the balanced orientation face bound](grh_optimal_balanced_orientation_face_support_23_227_20261210.md) optimizes ordinary axes. The two operations commute only after changing the face weights. A contracted pair is revealed with probability 6/7, whereas a singleton is revealed with probability 2/3. The sharp parity choice uses the most frequently revealed quotient coordinates.

## Which ties can occur

Work with nonnegative mixtures of the generator orientation cubes at fixed cyclic orders b_i>2. For the normalized multiplier, put x_i=cot(θ_i/2), so the real part is the real part of E product_i(1−i ε_i x_i), after division by the positive product of the symmetric factors. The extreme x_i are independently ±C_i, with C_i=cot(π/b_i). To test a marginal on any subset, average each omitted x_i over ±C_i: independence makes each omitted factor average to 1. Strict positivity is inherited by every marginal.

Two axes are tied if ε_i=±ε_j on the whole orientation support. Ties form equivalence classes. A class of at least three is impossible: its three-axis marginal, at the extremal x_i with the matching signs, has real part 1−C_iC_j−C_iC_l−C_jC_l≤0 because C_i≥1/√3. A tied pair marginal has real part 1−η x_i x_j where η=±1 is its relative sign, so it requires C_i C_j<1. This is exactly 1/b_i+1/b_j>1/2. Thus **all ties form a matching of admissible pairs**. Conversely any such matching supports a positive orientation mixture: take independent fair quotient signs. Each block has a positive real averaged multiplier at every primitive character.

## Sharp optimization in the normalized quotient

Prescribe such a matching of r pairs on k axes and contract to m=k−r quotient coordinates. Take nonnegative mixtures with unit weight per antipodal pair of quotient signs (or equivalently normalize the fair sum to a probability). Work within this class, and impose that the quotient orientation law is balanced on all parities of size less than an odd d≥3. In particular d=3 imposes just balanced individual marginals, because the antipodal normalization already balances the even ones.

A block's primitive multiplier with quotient sign + or − is a conjugate pair. Its real part is positive by admissibility, and the real part of the averaged full multiplier is exactly the product of the block real parts by antipodal normalization. This proves positivity even on overlapping cyclotomic fields. Every block still kills imprimitive characters because every individual difference does.

For a singleton there is one empty spatial state and one nonempty state per sign. For a pair there is one empty state and three nonempty states per sign, from choosing either site or both. Set a_j=1 for singletons and a_j=3 for pairs. The number of possible spatial sites is
    B=product_j(1+2a_j)=7^r 3^(k−2r).
Uniform random choice of such a site reveals the quotient sign on each coordinate j with probability p_j=2a_j/(1+2a_j), independently. In particular p_j is 2/3 or 6/7. The coefficient at a site can vanish only if no positive-weight orientation matches it, since the orientation-cube contributions there all have one sign.

If f is the odd centered orientation density with |f|≤1 on the quotient cube, a site is absent exactly when Z=−1 for Z the conditional average of f over its completions. Orthogonality conditional on the set of revealed coordinates gives
    E Z² = sum_U (product_(j in U) p_j) fhat(U)².
Balance restricts U to size at least d; thus E Z² is at most the product of the d largest p_j. By symmetry the number of holes is at most half of B times this product. This bound is attained by one parity on d most revealed coordinates. As in Shannon's unweighted proof, equality in the variance and saturation steps forces a single such parity: pick a nonzero degree-d coefficient and look at the sites revealing exactly that set. For d>m the only allowed f is zero, and there are no holes.

Therefore, for a fixed admissible matching, the exact quotient-normalized support is
    B [1 − (1/2) (6/7)^min(r,d) (2/3)^(d−min(r,d))]
when d≤m, and B otherwise. This result does not assert an optimum among arbitrary orientation laws at the fixed conductor, where the antipodal weights may vary. No extra tie is introduced by the optimizer when d≥3, since its pair marginals on quotient axes are full.

For example, with three axes and an allowed pair the quotient has just two axes, giving 21 as before. With four axes and one tied pair, the balanced quotient gives 51 instead of the universal four-axis first-balanced minimum of 69. At an actual Dirichlet conductor the only admissible pairs of orders exceeding two require an order-three axis: (3,3), (3,4), or (3,5). There is at most one order-three final axis, from the prime 3. The matching formulation nevertheless applies to arbitrary cyclic test boards.
