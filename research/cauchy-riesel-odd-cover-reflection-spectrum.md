# The odd free clock has a divisor-by-divisor Jacobian spectrum

Continue the [24-crossing Riesel chart](https://github.com/eliottcassidy2000/math/blob/f717485f397ee42fd9c0811b4d3b70a12337300f/research/fermat-riesel-24-crossings-genus-signed-phase-cube.md) and [triple-cover comparison](https://github.com/eliottcassidy2000/math/blob/6155f0695a3d535921374e8887f8be8ddf583fb3/research/heraclitus-riesel-petersen-five-clock-simple-jacobian-and-24-phase-prym.md). The following applies to any *connected unramified cyclic cover* X→B of odd degree d≥3 of a complex genus-two curve. It does not assert that an arbitrary new graph clock realizes such a cover.

The hyperelliptic involution of B acts by −1 on H_1(B,Z), so it preserves the kernel of the cyclic monodromy and lifts to τ with τστ^−1=σ^−1, where σ generates the deck group. If τ²=σ^j, conjugation by τ gives 2j=0 modulo d, so τ²=1. Above each of the six fixed points below, an involution i↦c−i on the odd cyclic fiber fixes exactly one point. Hence E=X/τ has genus (d−1)/2 by Riemann–Hurwitz, with g(X)=d+1. The other reflection στ is conjugate to τ, because 2 is invertible mod d.

The connected norm kernel P is isogenous to J(E)². For the proof, pull back from X/τ and X/(στ). Their tangent images are fixed by the respective reflections; the base involution acts by −1 on J(B), hence both images lie in P. Their intersection on tangents is fixed by σ and therefore zero in P. Together they have dimension d−1, the dimension of P. Addition thus gives an isogeny. This uses tangents to establish finite kernel, not a claim that polarizations split or that the intersection of abelian subvarieties is trivial as a finite group.

There is a finer read retaining the named clock. A primitive order-e character, e|d and e>1, occurs once on H^0(X,Ω¹): the eigensheaf on B is the canonical line bundle tensored by a nontrivial degree-zero torsion line. Its space of sections has dimension 1 by Riemann–Roch, since the inverse torsion line has no nonzero section. The trivial character occurs twice. Reflection swaps reciprocal characters and acts by −1 on the two base forms, so the σ+σ^−1 eigenvalues on H^0(E,Ω¹) are exactly ζ+ζ^−1 for one ζ from each reciprocal pair of nontrivial d-th roots. The operator σ+σ^−1 descends as a rational endomorphism of J(E), using the τ-invariant projector (1+τ)/2. Over Q the distinct minimal polynomials for different orders e give projectors, by the polynomial Chinese remainder theorem. Consequently
```
 J(E) ~ ∏_(e|d, e>1) A_e,
 dim A_e = φ(e)/2,
 Q(ζ_e+ζ_e^−1) ↪ End^0(A_e).
```
The field acts with each real embedding once on holomorphic differentials. Nothing in this argument establishes absolute simplicity of the factors.

At d=3 the only component is elliptical; in an odd free d=9 clock the order-3 elliptic component survives and order 9 adds a threefold with real cubic multiplication. At d=5 the reflection quotient instead has dimension two with real quadratic multiplication. This is a different construction from the *branched* Petersen curve y²=x⁵−1, whose genus-two Jacobian has full quartic CM and no elliptic factor. The test is which clock characters survive reflection and with what multiplicity, not merely whether both constructions use five phases. Neither construction produces a Riesel covering or an arithmetic rank assertion.
