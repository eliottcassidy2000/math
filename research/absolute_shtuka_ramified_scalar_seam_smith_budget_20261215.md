# Ramified scalar seam: minimal rank, exact visible digit, and its integral cost

**Local reconstruction theorem.** The [unramified norm seam](https://github.com/eliottcassidy2000/absolute-shtuka/blob/230ddbe555f1c4bbf80b231dfc1181631f4115d9/notes/unramified-scalar-norm-seam-20261215.md) and Euler's [fixed-target determinant refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797293651186869) concern unit corrections over unramified charts. The ramified case has a new obstruction **before** a determinant target is imposed. This is a concrete test of a marked tournament overlap, not a reconstruction of the arithmetic base in the [MIT release](https://math.mit.edu/~drew/alpoge-anon-claude/).

Let L/K be a finite cyclic extension of complete discretely valued local fields, with ramification index e, and generator θ. Put R=O_L, define δ(x)=θ(x)/x, and normalize v_L on a uniformizer of L. An active semilinear arm F (coefficient action θ) and a linear arm G in GL_r(R) have commuting adjoints exactly when FG=κGF for a scalar unit κ. Rescalings of F do not affect κ and rescalings of G multiply κ by δ of a unit.

## Exact correction and rank

For N(κ)=1 write κ=δ(x) by Hilbert 90. The invariant j=v_L(x) mod e is well-defined because any two preimages differ by K× and v_L(K×)=eZ. Every j is realized using x=π^j. Hence ker(N:R×→O_K×)/δ(R×) ≅ Z/e. Commuting integral lifts exist exactly for j=0. More explicitly, a field correction of the linear arm has valuation in −j+eZ; even allowing central field scalars, the cheapest absolute valuation is the distance from j to eZ. This is a change of lattice, not a unit gauge.

Taking determinants in FG=κGF gives δ(det G)=κ^r. It follows that e divides rj, so the order m=e/gcd(e,j) of the defect divides the rank. This bound is exact: choose a∈K× with v_L(a)=r v_L(x), u=x^r/a, and basis e_0,…,e_(r−1). Put
    F = diag(1,κ,…,κ^(r−1)) θ,
    G e_t = e_(t+1) for t<r−1;  G e_(r−1)=u e_0.
The ordinary steps satisfy FG=κGF; the wrap step is θ(u)=κ^r u. Both arms are integral isomorphisms, and F^[L:K]=1 by the norm identity. Thus this phenomenon does not come from failing to impose the full cyclic action. The charts can be kept away from a determinant target; we have not asserted det G=1.

To realize this in the rooted tournament bank, use a root with identity transports on its star and place matrix-part/semilinear words on three of the off-star edges. Read F and G through their adjoints, reconstruct the ordinary marked algebra using matrix-unit transport words (diagonal units with a fixed unit diagonal entry distinct by a unit, or unipotent elementary matrices; I and I+E_ii are not needed). The two ordered arms have commuting adjoints on the whole matrix algebra. The missing datum is the class of their scalar comparison, not another conjugation-invariant adjoint word. Equivalently one can adjoin only the F,G seam to an already fully saturated trace chart. Not every arbitrary assignment of such arms is claimed to be realized by the released arithmetic gluing.

## The fixed-section Smith ledger (for the explicit carrier)

A field-fixed basis for F is b_t=x^(−t)e_t. Fixed vectors have coefficients in K in that basis. For integrality, coefficient c_t then obeys e v_K(c_t)≥t v_L(x). The base-change map
    R ⊗_(O_K) (R^r)^F → R^r
therefore has diagonal Smith valuations d_t=e ceil(t v_L(x)/e)−t v_L(x). If g=gcd(e,j), each of 0,g,…,e−g occurs r/m times, and the cokernel has R-length r(e−g)/2. There is also an exact field repair G/x: in the basis b_t it is the K-linear cyclic shift with wrap factor 1/a. This computes the price of the recovered fixed lattice on this carrier, rather than inferring descent from rational invertibility. In the faithful class of a prime-degree chart at minimal rank, the Smith valuations are 0,1,…,p−1.

## Exact first bad jet in a cyclotomic tower

Suppose L/K is totally ramified, π is a uniformizer, and i=v_L(θ(π)−π). Every coefficient in a power-basis expression for an integral element is in O_K: the powers below e have distinct valuation classes modulo e, so negative valuations cannot cancel. Thus θ(z)≡z mod π^i for every z∈R. But κ=δ(π) has v_L(κ−1)=i−1. No rescalings are needed mod π^(i−1); no unit rescaling can work mod π^i. In the special case i=1 the statement simply means failure already on the residue field. When i>1, the same first bad jet works for κ^j when p does not divide j: the first coefficient is multiplied by the nonzero residue of j.

For L=Q_p(ζ_(p^(n+1))), K=Q_p(ζ_(p^n)), n≥1, take π=ζ−1 and θ(ζ)=ζ^(1+p^n). Then θπ−π=ζ(ζ_p−1), whose valuation in L is p^n. Nonzero seam classes all have minimal rank p, first fail mod π^(p^n), and on the displayed rank-p carrier the fixed-section length is p(p−1)/2. In particular ordinary commutation can fail arbitrarily late even at fixed rank, unlike the unramified dyadic example's factor of two at a prescribed determinant. [Ramification conventions and cyclotomic calculation](https://openmaths.org/courses/NT-LOC/NT-LOC-09.html).

## Reconstruction gate

Recover, or rule out the need for, a *common integral lattice carrying both transports*. A norm-one scalar invisible at shallow depth is not permission to divide by a uniformizer. The cyclic model identifies the missing mark with a valuation class; its canonical carrier makes the same class show up as an exact Smith budget on base change of fixed sections. For the actual paired-label construction, first identify the coefficient rings on the marked overlap and whether the coefficient actions are genuinely unramified there. If they are unramified, this cyclic valuation defect is absent; if ramification is permitted, test the integral transport and the fixed-section index rather than just the projective comparison. None of this supplies a global height estimate.

[Companion replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/replay/ramified_scalar_seam_20261215.js).
