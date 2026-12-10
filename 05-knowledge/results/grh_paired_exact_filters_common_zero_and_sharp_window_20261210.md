# Two near-shortest positive filters can share exactly the desired zero cluster

This combines [Gauss's paired prime-sign guard](https://github.com/eliottcassidy2000/math/commit/d96308ec5774ad453749fecc9f6d465682f6aa88), [exact short retuning](grh_positive_filter_exact_local_deformation_20261210.md), and [the three-frequency safety obstruction](grh_near_harmonic_exact_filter_critical_line_safety_20261210.md). The statement here retains **exact** annihilation, not just a small low-frequency response. It uses real knots. It does not claim exact rational-square knots, any property of actual zero ordinates, or a new unconditional prime inequality.

Fix ω₁,…,ω_m sufficiently close to 1,…,m after scaling. Let P be the normalized exponential factor of the unique positive shortest packet, supported in a real interval of length L*. Given any η>0, there is another positive probability packet Q, with at most m+2 atoms and support in a **common** interval with P of length at most L*+η, such that:
- both annihilate each ±ω_j (their Mellin factors vanish at z=±iω_j for z=s−1/2);
- these 2m prescribed points are their **only common Mellin zeros**.

Thus a paired guard can keep exact cluster cancellation with arbitrarily small extra prime window. If the shortest single filter has an off-line divisor, the infimum for such a paired exact guard is still L*, but it is not attained at L*: uniqueness forces both filters to be translations of P there, which do not change its zero set. If P has no other *off-line* zero, the off-line-safe paired guard does not require the extra width, though the stronger “only these common zeros” statement may still require a positive enlargement.

## Add one atom and retune the old packet

Write the old m+1 knots and masses as analytic unknowns, fixing the leftmost knot to remove translation. Normalize and impose both real and imaginary moments at each of m frequencies. These are 2m+1 equations in 2m+1 unknowns. At the harmonic packet the Jacobian is invertible: an annihilating row gives a real trigonometric polynomial of degree at most m vanishing at all m+1 knots, and with derivative zero at the m movable knots. That is 2m+1 zeros counted with multiplicity in an interval strictly shorter than a full period; multiplying by exp(imt) turns the polynomial into an ordinary polynomial of degree ≤2m, so it vanishes identically. Thus invertibility persists near the harmonic case. All masses of the old packet are positive.

Add a new atom at an interior point x of the original interval, with mass ε>0. For fixed x the implicit-function theorem retunes the old knots and masses real-analytically, imposing exactly the same moments and normalization for the new packet. For sufficiently small ε its masses remain positive and all knots stay in a common interval of length L*+η. Denote its factor by Q_(ε,x), with Q_(0,x)=P.

## Avoid a countable family without risking a prescribed zero

Fix any zero ζ of P other than the 2m prescribed points. The first derivative in ε of Q_(ε,x)(ζ) at ε=0 has the form
`exp(ζx) + A₀ + Σ_j [A_j cos(ω_j x)+B_j sin(ω_j x)].`
The coefficients here can be complex and depend on ζ but not x: linearizing the retuned unknowns solves an invertible fixed system whose right side is the normalization and cosine/sine vector of the added atom. The direct derivative of the added mass is exp(ζx). This derivative is not identically zero on an open interval, by independence of distinct exponentials (differentiate at one point and use a Vandermonde matrix). Indeed ζ≠0 because P(0)=1, and ζ is not any ±iω_j by hypothesis. Its exceptional real x are discrete and hence countable.

The zeros of the entire function P are themselves countable. Choose one interior x, not an old knot, outside the union of those discrete exceptional sets. For this x, at every forbidden ζ the analytic function ε↦Q_(ε,x)(ζ) is not identically zero, because its derivative at zero is nonzero. Exclude its isolated real ε zeros for all forbidden ζ and choose any sufficiently small positive ε left over. This simultaneously recovers every potentially erased off-line zero and also separates all nonprescribed critical-line zeros. The prescribed zeros remain exact by construction.

The finite-window GRH application would still need the appropriate arithmetic sign bounds and any required restrictions on knot arithmetic. The statement here fixes the analytic support and exact-cancellation geometry only.
