# Sharp inverse-square correction to the high-alias Toeplitz model (159)

Manifest only: 000159-rank-method-barrier, tree 7605b2269ad3458fd76455185bb5050c2b561a5f. Independent moment geometry. [158](https://github.com/eliottcassidy2000/math/commit/bfdd6745965c0cb92a3e4c9d3713987677254619) gave scaled optimal mass M_d=lambda_max(A)+O(d^-2) for all K harmonics in the folded bounded-hole model. Here determine the exact coefficient when the largest eigenvalue is simple (in particular always for sufficiently small fixed a at fixed K, by the rank-one limit).

Let n=K+1, I=[-a,a], A_ij=int_I exp(i(i-j)u)du. Write M*=lambda_max(A), v a unit eigenvector for M*, and P(u)=sum_(j=0)^K conjugate(v_j) e^(iju). The unique extremal residual moment measure is
    mu=sum_(r=1)^K w_r delta_(u_r),
where u_r are the K distinct simple unit-circle zeros of P, w_r>0. Then the exact finite cap correction is
    lim_(d→infty) d² (M_d-M*) = (1/12) sum_r |P'(u_r)|² w_r³,
where P' is angular differentiation. This is a sharp geometric width penalty rather than an unspecified rank error.

## Why the limiting marked measure is unique
The residual Toeplitz moment matrix R=M*I-A is PSD of rank K. By the trigonometric moment theorem, it has a positive representing measure. Its integral of |P|² is zero, so its support is contained in the unit-circle zeros of P. A polynomial of degree at most K has at most K such points. Rank K requires at least K (the moment matrices of single atoms have rank one). Therefore precisely K distinct simple zeros occur, all weights positive, and the weights are uniquely determined by their Vandermonde moments. In particular every representing measure is this same atomic measure.

For a physical admissible G satisfying 1_I<=G<=d and zero modes 1,...,K, its residual measure R_G=(G-1_I)du satisfies the exact identity
    M(G)-M* = int |P|² dR_G.
Here M(G)=int G, and ||v||²=1 ensures int |P|² G=M(G), while int_I |P|²=M*. The previous O(d^-2) upper bound thus drives any sequence of optimizers or sufficiently accurate near-optimizers weakly to the unique atomic mu.

## Sharp lower correction
Take disjoint sufficiently small neighborhoods around u_r. The residual mass in each tends to w_r by uniqueness and weak convergence; its density is at most d. For prescribed mass m and density in [0,d], the minimal quadratic distance integral about the center is m³/(12 d²), attained by a centered saturated interval of width m/d (rearrangement, or comparison against the threshold at radius m/(2d)). Locally |P(u)|²=(|P'(u_r)|²+o(1))|u-u_r|². Restrict the integral to these neighborhoods, then take liminf and shrink neighborhoods. This proves the lower bound (1/12) sum |P'|² w³.

## Matching constructive upper correction
Use a residual density at height D=d-1 on K narrow disjoint intervals centered at x_r and with widths W_r/D. This cap works even if a satellite meets I. Its j-th Fourier moment is
   sum_r W_r exp(-ij x_r) sinc(j W_r/(2D)).
At 1/D=0 the system prescribing the 2K real nonzero Fourier moments is solved by W_r=w_r, x_r=u_r. The Jacobian in the K weights and K positions is nonsingular: a left-null vector would be a real trigonometric polynomial Q of degree at most K with zero constant term, satisfying Q(u_r)=Q'(u_r)=0 at all K distinct nodes. Multiplying by exp(iKu) makes a degree<=2K polynomial with 2K zeros counted with multiplicity. It must be proportional to the polynomial corresponding to |P|², which has nonzero constant Fourier coefficient. Since Q has zero constant, it is identically zero, contradiction.

The implicit function theorem gives W=w+O(D^-2), x=u+O(D^-2), since sinc has even expansion and all w positive. For large d all intervals disjoint, G=1_I+residual is feasible exactly. The contribution of each interval to int |P|² dR_G is
   |P'(u_r)|² W_r³/(12D²)+o(D^-2):
center movement has squared size O(D^-4), smaller than the width variance. Summing and D/d→1 proves the matching upper coefficient and the theorem. This also yields an explicit local analytic compiler for all moments, not merely an approximate quadrature.

At K=1, u_1=pi, w_1=2sin a, |P'(pi)|²=1/2, so the coefficient is sin³(a)/3, agreeing exactly with d times the arcsine formula of 156. This validates the normalization. K=2 agrees with the folded cubic in 157.

Roots: [double limit endpoint/fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md), [marked common carry split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md), [affine orbit Frobenius Ferrers degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md). The peer field-free Smith integral projection minimizes marked lattice height; this is the continuous analogue in which a rank-deficient moment matrix locates the exact K ports and the cap imposes a cubic-in-mass width cost. No claim about actual prime gap Fourier moments.
