# A sharp difference between band-edge and strictly hyperbolic locked phases

In a positive p-periodic path with Dirichlet endpoint at zero, call a nonzero real transfer solution locked at parameter λ if x_(j+p)=c x_j for all j, for a real c≠0. A zero phase is a residue j modulo p with x_j=0. The [mixed-phase compression](./tournament-clock-one-synthetic-mark-global-gcd.md) uses these zeros to separate a genuinely locked line from finite-order elliptic rotation.

**Sharp count.** For odd p≥3, strictly hyperbolic locking (|c|≠1) can have floor(p/2) zero phases. For even p≥4, it has at most p/2−1 zero phases, and that is sharp. A locked solution with p/2 zero phases for even p is necessarily at the band edge, with trace 2(−1)^(p/2). At p=2 there is no strictly hyperbolic locked Dirichlet parameter.

## Why even saturation is a band edge

No two zero phases can be adjacent around the residue circle: two consecutive zero coordinates force all coordinates to vanish, including if they straddle the period seam. Thus there are at most floor(p/2). If equality holds for even p, they alternate around the period. Between two neighboring zeros at distance two, the coefficient 2−λm at the one nonzero site must vanish; the next nonzero coordinate is the negative of the previous one, regardless of coefficients at the zero sites. After p/2 such gaps the multiplier is c=(−1)^(p/2). In particular the masses at the nonzero phases are all equal, fixing the only possible λ; conversely this condition suffices, with all masses at the zero phases arbitrary and positive.

## Examples attaining both strict bounds

Use λ=2. Prescribe coefficients c_j=2−2m_j<2, so all masses are positive. A distance-two gap between consecutive zeros uses coefficient 0 at its one interior site and contributes multiplier −1 between the outgoing states at the endpoints. A distance-three gap uses two positive coefficients A and A⁻¹ at its two interior sites, where 1/2<A<2. The interior states are t, A·t and the next zero has outgoing state −A·t. Choose the coefficients at zeros arbitrarily below 2.

For odd p≥3, tile one period by one gap of length three and (p−3)/2 gaps of length two; choose A≠1. The multiplier has absolute value A, and every prescribed zero is a distinct phase. For even p≥6 use two length-three gaps and (p−6)/2 length-two gaps; choose their two A values with product unequal to one. This gives exactly p/2−1 zero phases. For p=4 take one gap of length four with interior coefficients 1, 9/5, 5/4. From outgoing state t the interior states are t,t,4t/5 and the next site is zero; the outgoing state is −4t/5. There are no additional zero phases in any example. Extending the exact coordinate relation by periodic repetition produces the locked solution globally. These phases concern a periodic spectral path, not an arithmetic Frobenius construction.
