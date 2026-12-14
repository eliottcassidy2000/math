# Exact threshold for quadratic-line Frobenius descent

The [moving-orbit obstruction](https://github.com/eliottcassidy2000/math/blob/d4c0c31695a999ba69b15039425949bca2c9a0ca/research/ramanujan_frobenius_schur_moving_orbit_obstruction_20261214.md) kills all even degrees divisible by three when v₃(p+1)=1 and doubling has odd order. Here is a positive result at higher cubic valuation, and an exact boundary for the natural construction using quadratic-field lines.

Let p be odd, p=2 mod 3, H=<2> in F_p^×, h=|H|, and n even. Set L=F_(p^n), K=F_(p²), b=v₃(p+1), e=v₃(n). A linewise packing means that each triple lies on one 1-dimensional K-linear subspace of L. Then:

1. If e<b, a perfect Frobenius-equivariant **linewise** Schur packing of L^×/H exists.
2. If e>=b and h is odd, no perfect equivariant linewise packing exists. Put g=gcd(p²−1,n/2). Already among the lines invariant under the square of Frobenius, at least 2g/3 distinct lines each lose at least `3^b [((p²−1)/(h·3^b)) mod 3]` quotient vertices. This is a lower bound for the **linewise** problem; it need not obstruct packings that mix lines.

## Construction: use one trace-one seed with a semilinear twist

On K^×/H, let χ be cubic, trivial on F_p^×. Let B be the perfect packet bank from the [trace-one seed](https://github.com/eliottcassidy2000/math/blob/e597772bd779d87c46e7444d39a8ac7f22c4ba54/research/schur_frobenius_descent_obstruction_finite_extensions_20261214.md): take x+x^p=1 with χ(x)≠1 and translate the packet by ker χ/H. The bank B is invariant under Frobenius on K and under multiplication by elements of its cubic kernel.

Frobenius φ permutes the K-lines of L. Pick a representative line in an orbit of length d, identify it with K by a nonzero generator a, and write φ^d(a)=λa with λ∈K^×. Its return map on coordinates is z ↦ λ z^(p^d). A scalar-translated version uB is fixed by this return map whenever χ(λ u^(p^d−1))=1. If d is odd then p^d−1=1 mod 3; choose χ(u) to cancel χ(λ). If d is even, the return map on K is the identity apart from λ, and λ^(n/d)=1. Now e<b forces the 3-primary part of the order of λ to be less than 3^b, so λ already is a cube in K. Both cases allow a return-invariant bank. Transport that bank by φ around the line orbit; there is no inconsistency on returning. Distinct line orbits are disjoint and the resulting packing covers all nonzero classes.

This can work even though the cubic character of L is trivial on K; for example p=71, b=2 and n=6. The recipe uses a different coordinate bank on each projective line, not translates of a single triangle by the ambient cubic kernel.

## Obstruction: fixed lines with an invisible scalar rotation

For every λ∈K of order dividing n/2, φ² has a K-eigenline with eigenvalue λ: solve a^(p²−1)=λ in the cyclic group L^×. The norm to K of λ is one exactly when λ^(n/2)=1; each such line is unique because the quotient of two nonzero solutions belongs to K. When e>=b, the g eigenvalues include 2g/3 noncubes in K, all of exact 3-adic order 3^b. On the corresponding lines, a linewise equivariant bank must respect scalar multiplication by λ, hence also its 3-primary factor of order 3^b. The latter has free orbits of length 3^b on K^×/H since 3 does not divide h.

No packet can be rotated by the order-three scalar on such a line when h is odd. Its representatives would have the form z,ζz,ζ²z up to H, and a literal Schur relation would require α+βζ−γζ²=0 with α,β,γ∈H. Because p=2 mod 3, the minimal polynomial of ζ over F_p is X²+X+1, forcing α=β=−γ, impossible. Hence each packet orbit consumes exactly three scalar orbits. A line has (p²−1)/(h·3^b) such orbits, an integer not divisible by 3, yielding the promised deficit. This is not a global lower bound without the linewise assumption: a triple can use three distinct K-lines.

For p=23 and n=6, g=3 and the two noncube eigenlines force a linewise deficit of six, coinciding with the independent global moving-orbit lower bound. For p=71 and n=18, g=9, h=35, and the six noncube eigenlines each force at least nine leftovers, so linewise descent loses at least 54. No global obstruction is claimed for that example. These are finite additive packets, not descent of vector bundles or a construction of an absolute shtuka.
