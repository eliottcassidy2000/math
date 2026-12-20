# One off-grid observable can recover the tangent spacing as well

[The fixed-phase ledger theorem](https://github.com/eliottcassidy2000/math/blob/6099f51be236b3fca931cc174415b5a6eed6c0e9/research/gauss-gilbreath-one-fixed-offgrid-ledger-reconstructs-lane.md) assumes a known tangent spacing s and uses the full expansion at cuts D=s(k+v). If instead the same one-weight tail is available on an ordinary fixed-spacing grid in physical units, the unknown spacing can be read from the leading sawtooth without locating any switch atom, provided the sampling step is below the true cell width.

Precisely, take a fixed p>0, sample T(D) at D=n d for known d>0, and assume 0<d/s<1. Let A=−sΔ''(s)>0 and define Y_n=(nd)^(p+1)T(nd). By the slope-plus-residual tail identity, uniformly on the cells and with the right convention at switches,
    
    Y_n = A s (nd/s−k(nd)) + O(n⁻¹).

Indeed H'=A s r/D+O(D⁻²), and both other terms are O(D^(-p−2)) since H=O(D⁻¹). The nearest-count phase differs from the exact phase only in shrinking strips about the half-integers. An irrational rotation visits those strips with density zero: bound them by any fixed neighborhood, use equidistribution, then shrink that neighborhood. Thus Y_n has the same limiting joint empirical law with Y_(n+1) as (A s r, A s r_shifted) for a uniform centered phase r and one step α=d/s. The increment has exactly two limiting empirical masses:

    Y_(n+1)−Y_n → in empirical law
        A d       with mass 1−α,
        A(d−s)    with mass α.

Their distance is A s. Either the two masses or the ratio of the positive atom to their distance determines α uniquely. Thus the physical sampling grid identifies s and A. This is an identifiability statement at the leading-order level. Recovering higher Taylor coefficients still calls for controlled fixed-phase reads once that spacing is known; empirical increment distributions alone do not supply their resolution. For rational rotations, write α=a/b in lowest terms. Every non-half-integer phase eventually stays outside the shrinking switch strips. At exact half-integer phase, the active count is eventually consistent from period to period: the centered switch displacement is analytic in inverse count and therefore has constant sign for all sufficiently large count, or it vanishes identically and the right convention applies. Thus the limiting sawtooth has period b, with exactly a wraps per period (the active count grows by a over that period). The two limiting increment values and masses are therefore exactly as above. Both masses are nonzero for 0<α<1.

This is an inverse result for the Gaussian model, not an estimate for actual primes.
