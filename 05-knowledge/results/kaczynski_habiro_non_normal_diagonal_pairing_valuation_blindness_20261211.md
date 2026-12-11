# Every valuation can miss an exact Artin comparison defect

In the [cyclic surface comparison](./kaczynski_habiro_toric_hidden_pairing_and_sharp_obstruction_20261211.md), an exceptional valuation recovered the whole integral diagonal ideal. This does not extend to general cyclic quotient charts: there is a tame four-variable example in which *all* valuation inequalities accept a scalar whose diagonal comparison does not lift. Its square does lift. The same witness applies to an individual weight pairing. This is a toric/formal model, not an assertion about Scholze's analytic Habiro ring.

Let B=k[u,v,x,y] over a field containing the 27th roots of unity, with 27 invertible, and give the variables weights -9,-6,-1,1 modulo 27. Let S=B_0, I_j=B_j B_(-j), and J=intersection_j I_j, the diagonal denominator ideal. Take three invariant monomials

    m = u v^3 x^2 y^2,
    f = v^4 x^4 y,
    g = u^2 v^2 y^3.

They satisfy m^2=f g. Both f and g belong to J, but m does not belong even to I_3. Hence m is integral over both ideals but outside them, with exact first successful power two. In particular for every valuation centered on S, 2 v(m)=v(f)+v(g)>=2 v(J), so v(m)>=v(J). Adding exceptional valuations or taking all such tests cannot solve this failure.

## The complete residue calculation

An invariant monomial belongs to I_j iff some submonomial has weight j. Membership in J requires every residue. For m the u,v choices give the multiples of three {0,6,9,12,15,18,21}. The x,y choices shift by an integer in [-2,2], whose only multiple of three is zero. Thus +3 and -3 are missing. All other residues occur: the listed centers are separated by at most six, and the only gaps of length six have the indicated missing midpoint.

For f the v choices have centers {0,3,9,15,21}; the x,y offsets fill [-4,1], a six-point interval. The cyclic gaps between centers are each at most six, so every residue occurs. For g the u,v choices give all multiples of three: the v options are distinct modulo nine and the u options give all three lifts of each. The y offsets 0,1,2,3 fill the remaining residues. This proves the entire obstruction without a search assumption.

In the formal semilinear square-zero construction of the earlier note, take N=S/I_3 at weight 3. Then m acts nontrivially on the true negative-degree obstruction (its action on the class of 1 is nonzero), while m^2 acts as zero. The valuation picture correctly bounds a closure, but cannot tell whether one or two applications of this marked scalar are needed. The square-root equation makes the loss of that integral distinction literal.

## Inflation, including a size relevant to p-1

The example persists at degree d=27M for every M>=1. Scale the four original weights by M; if M>1 add two variables of weights -1,+1 and multiply m,f,g by the same monomial in those two variables with exponents (M-1,M-1). Their new weights are still zero and m^2=f g still holds. The extra submonomial shifts range over [-(M-1),M-1], whose only multiple of M is zero. Thus the missing residue 3M in m cannot be filled. Both comparison endpoints have every residue at the multiples of M, and the extra shifts then fill every residue modulo d. This yields the same exact single-weight and diagonal failure. In particular M=4 works with d=108=109-1 over F_109, where all the deck characters are already available in the coefficient field.

The contrast with the earlier valuation atlas is sharp: in that surface scheme a finite marked set of rank-one norms recovered the ideal itself. Here no valuation-only atlas recovers the exact pairing, even though the denominator failure has a degree-two equation with two certified endpoints. A gluing prescription using heights can still record the closure, but an exact linear lift needs an additional discrete pairing readout.

Archive checks: the [Newton V-branch calculation](https://github.com/eliottcassidy2000/math/commit/6aa19cc3fc452d78b3d5fe143192aa30043c9215) suggested comparing slope data with the discrete roots behind it; the [AMM transportation integrality gap](https://github.com/eliottcassidy2000/math/commit/09aea4de975f47562422632fd4df5b1d2b3a1ab1) suggested checking a fractional midpoint of two certified endpoints; the [all-depth dyadic one-hole law](https://github.com/eliottcassidy2000/math/commit/bddf00ed00428172f190a373d7fef22b4a8816f5) suggested inflation that protects the exact missing cell instead of extrapolating an enumeration.
