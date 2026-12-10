# The whole grid census recovers every positive lonely-time interval

**Status: PROVED.** For a reflection-symmetric finite rational union on the time circle, disjoint from zero, the unshifted grid counts at all denominators determine every positive-length component exactly. They determine the number of isolated points of each reduced denominator, but not their numerators in general. This sharpens the [endpoint denominator ledger](riemann_lrc_grid_counts_endpoint_denominators_20261210.md). It applies to actual integer-speed good sets at rational thresholds; the counterexample to point-phase recovery in the preceding note is an abstract rational union.

## Split absolute denominators from signed boundaries

Let N(q) be the good count on the q-grid, mu the measure and L a common denominator of all endpoints. From the earlier note, E(q)=N(q)-q*mu is periodic mod L and its reflected sum recovers the total endpoint denominator histogram. Use the odd part F(q)=(E(q)-E(-q))/2; interpret E(-q) by periodicity.

Set psi(x)={x}-1/2 for nonintegral x and psi(x)=0 for integral x. For one component [a,b] the centered count is exactly psi(qa)-psi(qb) plus half the number of its endpoints integral after multiplication by q. Thus
`F(q) = sum_(d divides L) sum_(u in units mod d) m_d(u) psi(qu/d),`
where m_d(u) records one plus for a left endpoint at u/d and one minus for a right endpoint there. Reflection symmetry gives m_d(-u)=-m_d(u). An isolated point cancels in this signed ledger at its own position.

## Invert via additive conductors, then multiplicative characters

Take the normalized additive Fourier transform of F on Z/L. A term from endpoints of reduced denominator e has period e in q, so only contributes at frequencies of additive conductor dividing e. Work through candidate denominators d in decreasing order, subtracting those already recovered. At frequencies of exact conductor d, the remaining diagonal block acts by
`m_d(u) -> [sum_u m_d(u) psiHat_d(k*u^(-1))]_(k in units mod d).`

For k a unit, the finite geometric sum gives
`psiHat_d(k) = i/(2d) * cot(pi*k/d)`
using the negative sign convention in the Fourier exponential. Thus the diagonal block is multiplicative convolution by a cotangent vector. Its character eigenvalues on the odd subspace are nonzero: for odd chi mod d,
`sum_(k in units mod d) chi(k) cot(pi*k/d) = (2d/pi) L(1,chi).`
This follows by pairing positive and negative terms in the cotangent partial fraction expansion; see [Girstmair's cotangent matrix formulation](https://www.impan.pl/shop/en/publication/transaction/download/product/82413#page=6). Dirichlet's nonvanishing at 1 for nonprincipal characters applies equally to imprimitive odd characters (see [Dirichlet's original argument](https://arxiv.org/abs/0808.1408)). Depending on the character-transform convention, the eigenvalue uses chi or its conjugate; both are nonzero. There is no odd subspace at d=1 or 2. The triangular recursion therefore recovers every signed m_d uniquely.

The nonzero signed endpoint ledger gives the left and right ends of all positive-length components. Sorting them in [0,1), which starts outside the set, pairs them uniquely. Subtract their endpoint counts from the total denominator histogram and divide the remainder by two to get isolated-point counts. Conversely these intervals and isolated denominator counts plainly reconstruct N(q) at every q.

## Why nonunit sample clocks matter

Already at d=14 the odd signed vector m(u) equal to the quadratic character of u mod 7 is missed by all **unit** q mod 14. Directly summing psi(qu/14) against m gives zero for q=1,3,5,9,11,13, but gives -1 at q=2. The additive transform above uses the whole q-row, including nonunits; restricting to unit grid moduli or treating an imprimitive character as invisible would lose information. This check concerns the linear decoder, not a speed tuple asserted to realize this signed vector.

The theorem is an exact identifiability result. It does not claim that acquiring a complete period of grid counts is efficient or prove that LRC good sets always have positive-length components.
