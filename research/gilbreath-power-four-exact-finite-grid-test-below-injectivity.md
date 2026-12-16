# Exact finite power-four prime-grid tests, including equality cases

The [no-switch theorem and limiting grid formula](https://github.com/eliottcassidy2000/math/blob/b9c7f843d7d87ef9941fa90d6e986ac65972ac95/research/gilbreath-power-four-complete-prime-grid-test-below-half.md) leave strict inequalities at asymptotic boundary points. [Euler independently gives the first/last-visit finite test](https://github.com/eliottcassidy2000/math/blob/b06ac4e9fccf3bb092b9aaf0a6224358991f4e84/research/gilbreath-power-four-exact-finite-grid-equality-test.md). The finite geometry gives an exact local algorithm whenever the allowed arc stays a fixed distance below 1/4 and the tower is long enough. The endpoint correction affects the finite inequalities and may not be silently discarded.

Take n=4m, an odd wheel prime p, and k powers of four with N=k−1 and Q=4^N. At a unit center the exact shifts are ((p+1)/(2p)+4^j u\pmod1) with (u=a/p\not\equiv0\pmod1). Include 0. In the two-lane complement-interval region let L be the available interval cardinality, so the exact span threshold is (\delta_f=(L-1)/p). If L≤0 there is no unit phase. Fix any (delta_*<1/4) with (delta_f+1/(2p)≤delta_*). Define

    η=1−4δ_*,       C=1+ceil(δ_*/η).

**Theorem.** For N≥C+1 the exact wheel test is a finite union of closed interval checks, indexed only by the periodic centers of periods at most C from the [short-arc dictionary](https://github.com/eliottcassidy2000/math/blob/66402954de7e8f236955d5fc813dbc93093148e4/research/gilbreath-power-four-rational-orbit-dictionary-short-arcs.md). Each center uses at most two groups of ((d+1)^2) linear rational inequalities (d is its period). The check handles equality, centers of denominator divisible by p, and a viable interval lying entirely to one side of its periodic center.

## An explicit finite cutoff for the dictionary

If the exact shifts and zero fit, subtract 1/(2p) from all shifted points other than the anchor. Their continuum positions and zero fit in some real arc I of width at most δ_*. Partition I into C bins of length strictly less than η. The [injective-arc argument](https://github.com/eliottcassidy2000/math/blob/aec5216ef55808e84df654d99c58f2253544056b/research/gilbreath-power-four-injective-arc-rational-centers.md) gives two of the last C+1 positions, at i<j with d=j−i≤C, whose difference has magnitude less than η. The periodic center y_0 is at distance at most

    η·4^(C−N)/(4^d−1)

from x_0. For its first d iterates, the circle distance from the given orbit is at most ((\eta/3)4^{C-N}), since (4^{d-1}/(4^d-1)≤1/3). Enlarge I on both sides by that distance. Its width is at most δ_*+η/6<1/4 for N≥C+1. The entire periodic orbit fits in this common enlarged arc, so it belongs to the dictionary. The long-gap no-switch theorem now applies exactly. Close initial points choose the correct adjacent gap: alternatively, their observed same signed recursion through the first d visits follows directly from the backwards comparison at i,j and gives the same chart.

## Rational inequalities, not numerical nearest-phase decisions

For each candidate y with period d, use its real representatives straddling 0 (at period one use the appropriate ±1/6 fixed point). Write (u_0=y_0-1/2\pmod1). An integer grid point (u=a/p), choosing a lift near (u_0), corresponds to (w=Q(a/p-u_0)). Then the finite shifted values in the aligned lift are exactly

    z_j = y_(j mod d) + 4^(j−N) w + 1/(2p),      0≤j≤N.

Use two cases. For w≥0 let F_top be the last occurrence of each period position and F_bottom be the first occurrence of each. For w≤0 reverse them. Add the constant zero to each list. Impose

    every z_top − z_bottom ≤ δ_f,

as well as the indicated sign of w. These are affine inequalities in w with rational coefficients. The extremum within a periodic position is at its first or last occurrence because its perturbation is monotone, so they are equivalent to the total span test. Since 0 is included and δ_f<1/4, a passing real span is itself a passing arc on the wheel; no separate carry assertion is needed for sufficiency. Necessity follows from the extracted center and the no-switch identity. An integer point a passes if it satisfies the closed interval in (w=Q(a/p-u_0)) and (a\not\equiv0\pmod p); this is a floor/ceiling test excluding multiples of p. In particular using only the two adjacent grid points can miss a small interval slightly displaced to one side at a finite equality.

This is still an exact **per-prime** read. It does not solve the joint CRT minimization across primes, nor claim that the resulting admissible offsets are prime.

## A finite case where both adjacent points of both centers miss

For p=100003, k=7 and n=233344 the permitted span is 16665 points on the p-clock. The two available rational centers are 1/3 and 2/3. The nearest grid numerators on their two sides are 33334,33335,66668,66669. Their exact spans (including the finite displacement) are respectively 18032,16666,16667,18033, so none passes. But numerator **33336** has span exactly 16665 and passes. Numerator 66666 passes as well. Thus no universal exact nearest-point rule is available, even in the fixed-point regime. The limiting nearest-point rule with separated margins is unaffected.

Replay: use the integer shifts ((p+1)/2+4^j a\pmod p) for j=0,…,6, include 0, and subtract the largest cyclic gap from p. Here (4^{-1}=(p+1)/4) mod p; the complement length is (L=p-n/4-(p+1)/4=16666). The difference between the finite span and the continuum margin is precisely large enough to matter.

## The fixed-point band has a one-breakpoint integer formula

If the finite dictionary bound is strictly below 1/5 so that both fixed points are the only candidates, the finite decision has a still simpler closed form. Use the negative fixed point (y=-1/6), reflect its finite lift, and put (B=(p-3)/6), (r=p/3-a) for integer grid numerator a. In p-clock units its reflected positions are exactly (B+4^j r), (0≤j≤N), with 0 also included. The positive fixed point gives the **same residue class of r modulo 1**, but replaces B by B+1: use the reflection (a\mapsto p-a). For (r≥0) the span is (B+Qr). For (r≤0), putting (ell=-r), the span is
[
\max(B-\ell,(Q-1)\ell).
]
The expressions assume (B-\ell≥0), which is automatic for any passing candidate at the cutoff with (Q≥4) and p sufficiently large (otherwise the endpoint spread already exceeds the arc). They show that the positive fixed chart never gives a smaller feasible span than its paired negative chart in this band.

To minimize, test the least nonnegative (r\equiv p/3\pmod1), and the at most two lattice values of (ell>0), (ell\equiv-p/3\pmod1), bracketing (B/Q). If there is no positive lattice value below the breakpoint, only the next one is needed. The relevant small coordinates give nonzero grid points for large p; the exact interval test above covers degenerate small cases. The breakpoint is the solution of (B-\ell=(Q-1)\ell), so the two slopes on its sides have magnitudes 1 and (Q-1). This is why nearest to the **periodic center** and nearest on the **optimal feasible side** need not agree. For the example above (B/Q\approx4.069) with allowed (ell\equiv2/3\pmod1), and the optimal coordinate is (ell=11/3), at numerator a=33338. It improves the already passing farther neighbor a=33336 by two more grid units.
