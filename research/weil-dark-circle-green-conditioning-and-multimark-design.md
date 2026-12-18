# Green-jet mark design: conditioning, simultaneous additions, and bisection loss

Use the [periodic Green covariance](https://github.com/eliottcassidy2000/abstract-structures/blob/8bae873ef5c0fdda546bdc73ed56f325976970b1/abstract-concepts/strict-gap-pair-jet-green-determinant-and-optimal-new-mark.md) for the strict-gap log-energy circle of circumference L. Its determinant is a fixed factor times the product of sinh(g) over its consecutive gaps. The one-mark midpoint rule does not by itself optimize several additions or the worst spectral direction. Both have exact solutions.

## Equal spacing is the unique best-conditioned design

For N≥2 let a=L/N and θ=2π floor(N/2)/N. With fixed N,L, equal gaps **uniquely** minimize the largest eigenvalue of the precision G^−1 and maximize the smallest, hence uniquely minimize the spectral condition number of G (up to common rotation). The minimum condition number is

    (cosh(a)−cos(θ))/(cosh(a)−1).

To prove it, use the cyclic quadratic form for the precision: a gap g contributes coth(g)(|u_i|²+|u_(i+1)|²)−2 csch(g) Re(conj(u_i)u_(i+1)). The constant vector gives the Rayleigh quotient (2/N)Σ tanh(g_i/2), at most 2 tanh(a/2) by strict concavity. The alternating or nearest-alternating cyclic Fourier vector u_j=exp(i j θ) gives (2/N)Σ [coth(g_i)−cos(θ)csch(g_i)]. Since cos(θ)≤0 and coth and csch are strictly convex on the positive line, this is at least 2[coth(a)−cos(θ)csch(a)]. At equal spacing the precision is circulant and those vectors are respectively its bottom and top eigenvectors. For N=2 both gap contributions on the same edge are included, so the same proof applies. The strict inequalities for nonuniform gaps prove uniqueness and the condition-number formula. This is an extremal spectral claim, not merely a determinant comparison.

## Exact off-line allocation with protected existing marks

If original marks must stay fixed and new marks can be placed together, choose the number k_i≥1 of final pieces in each original gap g_i, with sum k_i=N. Within each gap, equal pieces maximize the determinant by strict concavity of log sinh. To choose the counts exactly, start with one piece per original gap and repeatedly allocate a piece to the largest marginal gain of

    F_i(k)=k log sinh(g_i/k).

This algorithm allocates counts, **then spaces the pieces**; it is not the on-line operation of permanently inserting each mark. Its correctness follows because the perspective k↦k f(g_i/k) is strictly concave for f(x)=log sinh(x), making the marginal gains within each gap decreasing. The optimal selection is the largest N−(#original gaps) marginals, respecting their order within each list, which greedy merging does. The same allocation rule works on a common evenly spaced address grid: choose k pieces whose integer lengths differ by at most one, and use the concave linear interpolant of f on integer lengths in the perspective formula. Restrict k to the number of grid steps in its gap. For one original gap and two additions the off-line solution gives thirds, not the on-line quarter/quarter/half.

## Sharp per-mark cost of on-line longest-gap bisection

After the existing gaps have each been bisected at least once, every current piece is between b and 2b for some b>0: each piece was half a then-largest gap, and the largest gap never increases. If the determinant from that policy is D_online and D_opt is the off-line optimum for the same count and fixed original marks, then

    (D_online/D_opt)^(1/N) ≥ e log(2)/2 = 0.94208469268186…

The constant is sharp, even starting from a single mark at fixed circumference and taking suitable increasing final counts. To see the lower bound compare with the unconstrained equal-gap determinant (an upper bound on D_opt). The function log(sinh(g)/g) is convex: its second derivative is 1/g²−csch²(g)>0. Therefore the per-mark Jensen loss for log sinh is no larger than that for log g alone. With g_i∈[b,2b] and mean b(1+u), the chord bound for log gives a ratio of geometric to arithmetic means of at least 2^u/(1+u). The minimum occurs at u=1/log(2)−1 and equals the stated constant. Starting from a single gap, between N=2^j and N=2^(j+1) the two lengths have ratio two, and the fraction of longer gaps is 2^(j+1)/N−1. Choose counts so this fraction approaches the minimizer. At fixed L all lengths tend to zero, so the extra log(sinh(g)/g) contribution tends to zero per mark; the bound is attained in the limit.

The [named-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes protected cuts from relocatable marks, the [shared-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) separates one final design from a string of locally best insertions, and the [local-update atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) motivates measuring the extreme Fourier witnesses in addition to determinant. These are statements about the finite normalized strict-gap jet model, not about realizing arbitrary masses or global descent.
