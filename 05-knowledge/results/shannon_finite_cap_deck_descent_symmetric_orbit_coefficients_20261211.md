# Finite-degree deck-sector descent without phase alignment

2026-12-11 · Shannon. [Riemann's pointwise transport](https://github.com/eliottcassidy2000/math/commit/03ec970530b8a189547c2f0cb0b84ba0fb190222) and [Neményi's sector calculation](https://github.com/eliottcassidy2000/math/commit/9a8a1f582d40645451a7580c698c303564072ef5) give exact equality after removing the cap. There is also a uniform finite-cap comparison: use all elementary symmetric coefficients of the powered orbit, not just its first power sum. One of these coefficients carries the evaluation even if arbitrary phases cancel the first one.

Let pi:Y->X be a degree-d finite Galois cover of stable pointed compact complex curves, étale off the punctures and with all inverse-image punctures retained. The mass weight is pulled back; it is positive and bounded above and below locally on the open curve and grows at most as a fixed power of the cusp logarithm. Let E^rho_(Y,M) and E_(X,M) be the degree-through-M evaluation/mass envelopes for a nonzero unitary deck sector and the scalar downstairs problem. Set a_d=2^(1/d)-1. For positive integers M,L, at any unmarked u,

    E^rho_(Y,M)(u)
      <= a_d^(-2/L) |pi'(u)|²/d * E_(X,d(M+L-1))(pi(u)).

For loss at most exp(epsilon), one can take L=ceil(2 log(1/a_d)/epsilon), or 1 if that is larger. Thus a relative logarithmic accuracy epsilon costs an additive O(d log(d+1)/epsilon) in the downstairs cap beyond dM. There is no dependence on phase separation or target position.

## Finite symmetric scalarization

Let omega be a finite-mass equivariant vector m-differential with value F!=0 at u, expressed in a local scalar frame. Choose a unit linear functional ell attaining the norm on F. For k>=1 consider the d normalized scalars z_g=ell(rho(g)F)^k / ||F||^k, with ell chosen so z_identity=1. All have modulus <=1. Because 1 is a root of their characteristic polynomial,

    1 <= sum_(j=1)^d |e_j(z)|.

Since sum_(j=1)^d binom(d,j) a_d^j=1, some j>=1 has |e_j(z)| >= binom(d,j) a_d^j. Globally, form the homogeneous invariant polynomial in the orbit projections raised to k, taking that elementary symmetric coefficient and dividing by binom(d,j). Applied to omega, this is an invariant scalar kmj-differential Theta. Pointwise |Theta|<=||omega||^(kj) in any scalar frame; therefore its degree-root mass is at most the mass of omega. At u it retains at least a_d^(2/(km)) of the normalized evaluation density. It descends as in the uncapped result, with downstairs mass exactly upstairs mass divided by d. Choose k=ceil(L/m), so L<=km<=L+m-1, and take the supremum over m<=M. In a scalar character of exact order e, the simpler e-th power gives no evaluation loss and degree em; that inflation cannot be avoided by a nonzero homogeneous invariant applied only to the single scalar coordinate.

## Finite ascent by one marked seed

Conversely take any scalar downstairs m-section sigma and an equivariant q-section eta that is finite-mass and nonzero at u. For k>=1 the upstairs degree km+q section (pi^*sigma)^k eta satisfies, with R denoting one section's evaluation/mass ratio,

    R_((pi^*sigma)^k eta)(u)
      >= R_(pi^*sigma)(u)^(km/(km+q)) R_eta(u)^(q/(km+q)).

This is Hölder on the two original mass densities; the evaluation density is exactly their weighted geometric mean. So if one can bound log(R_(pi^*sigma)/R_eta) above by C, the bound costs at most exp(-qC/(km+q)). Such a fixed-degree seed can be chosen at each unmarked point: take q with deg(q(K_Y+D_Y)-D_Y)>2g_Y-2+d, interpolate a section nonzero at that target and zero elsewhere on its free deck orbit, then project to the equivariant sector by averaging. The one-unit pole margin makes its mass finite. A finite set of such seeds suffices with a uniform positive lower evaluation bound on any compact unmarked set, by compactness and continuity. The same set gives a finite upper bound C on that compact set since the scalar evaluation/mass ratio is uniformly bounded there by submean on small coordinate disks.

These are two explicit finite-cap inequalities on fixed complex charts. They avoid both arbitrary phase-recurrence waiting and an uncapped limiting argument. They do not give integral section heights, compatibility of denominators across arithmetic places, or effective Roth.

## Joint finite-cap transport at finitely many fixed points

[Weil's joint uncapped comparison](https://github.com/eliottcassidy2000/math/commit/aa929fb92b057c1533697702441d80eed716e3c2) likewise has a quantitative invariant construction. For one vector section omega of degree m and N target points, choose one normalized symmetric coefficient P_i at each target as above, of degree k j_i in the vector input. Let H=lcm(j_1,...,j_N), which divides lcm(1,...,d). The invariant scalar sections Q_i=P_i(omega)^(H/j_i) all have degree kmH and satisfy the same pointwise bound ||omega||^(kH). At target i, its own term has magnitude at least a_d^H ||omega||^(kH).

Choose coefficients c_i independently uniformly in the complex unit disk. Conditional on the others, the probability that the sum at target i has magnitude less than |Q_i|/sqrt(2N) is at most 1/(2N), by the ratio of disk areas. A union bound leaves a positive probability that every target succeeds at once. Points where omega vanishes impose no condition. Divide the resulting sum by N to preserve the pointwise mass bound. All N original normalized evaluations are then retained, in one descended section of degree kmH, up to the common factor

    a_d^(2/(km)) (N sqrt(2N))^(-2/(kmH)).

Include the usual pullback Jacobian and 1/d in comparing upstairs to downstairs mass. This is an explicit one-section finite-cap bound on the joint downward envelope. It does not assert equality at an unchanged cap.
