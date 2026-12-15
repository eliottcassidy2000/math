# Repeated-prime Fourier gluing: exact seams, sharp read costs, and integral duality

This extends the [ramified single-cycle mark](https://github.com/eliottcassidy2000/math/blob/a8e99e31d2dd50804f51f0f3a4ad04cc9ffbe31e/research/project11-cyclotomic-marked-order-and-ramified-precision.md) from p to p^a. It is an integral test for a supplied cyclic coefficient chart, not a construction of a global absolute shtuka.

Let R_a=Z_p[T]/(T^(p^a)−1), K_j=Q_p(ζ_(p^j)), O_j=Z_p[ζ_(p^j)], and O=∏_(j=0)^a O_j. At j=0 set ζ₀=1, O₀=Z_p, π₀=p, e₀=1. Otherwise use π_j=ζ_j−1 and e_j=p^(j−1)(p−1), so v_(π_j)(p)=e_j. Send every coefficient vector to all its named Fourier blocks in O. This embeds R_a in O with full rank.

## The actual repeated-prime seam is a truncated polynomial ring

For j≥1, the square comparing the previous order and the new primitive block is a pullback of rings:

    R_j = R_(j−1) ×_(F_p[ε]/ε^(p^(j−1))) O_j.

Indeed T^(p^j)−1=A·B with A=T^(p^(j−1))−1 and B=Φ_(p^j)(T). The monic relatively prime rational factors have (A)∩(B)=(AB) over Z_p[T]. Their common quotient is Z_p[T]/(A,B), and B≡p mod A, yielding the displayed seam with ε=T−1. On the primitive block the seam is the quotient by ζ_j^(p^(j−1))−1, of uniformizer order exactly p^(j−1). Thus two rows must agree on the whole nilpotent seam, not merely on the residue field. For instance at p=2,j=2 the seam is F₂[ε]/ε²: 0 on the earlier order and π₂ on the new block give equal residual scalars but cannot glue.

As an index, [O:R_a]=p^(1+p+⋯+p^(a−1)), since each pullback adds the order of its seam. More precisely the quotient as a Z_p module is ⊕_(j=0)^a (Z/p^(a−j))^(e_j). This is the ordinary full-cyclotomic version of the [real-chain reverse-basis argument](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/05-knowledge/results/real_cyclotomic_multichart_gluing_exact_smith_20261210.md): use the integral monic-triangular basis T^k∏_(l>j)Φ_(p^l)(T), 0≤k<e_j. On any block i≤j each later factor evaluates to p; on i>j a factor vanishes. Divide each column block by p^(a−j); its diagonal becomes the standard power basis and the comparison becomes unimodular triangular. The length of a single conductor entry below is different from these Smith exponents.

## Exact independent precision budgets for reconstructing coefficients

The largest ideal of O contained in R_a is C=∏_j π_j^(d_j)O_j, with

    d_0=a,
    d_j=(a−j)e_j+p^(j−1)  (1≤j≤a).

To see this, a vector supported on block j must be represented by a polynomial divisible by every other cyclotomic factor. Conversely the product of those other factors times any polynomial gives a legitimate supported block, with arbitrary multiple of its value at ζ_j. For j≥1 the earlier factors multiply to T^(p^(j−1))−1 and pay p^(j−1) uniformizer steps; the later factors each pay e_j because their value is p. At j=0 only the a later factors occur. A product ideal lies in R_a if and only if its supported blocks do, so this is the conductor.

Now fix h≥1. Suppose each Fourier block is read modulo π_j^(N_j), independently, without promising any stronger, already matched witness. All coefficients are determined mod p^h exactly when

    N_j ≥ h e_j+d_j for every j.

If the bounds hold, every permitted difference is in p^h C⊂p^h R_a. Conversely if one bound is missed, use a difference supported on that block with valuation h e_j+d_j−1. Its value lies in the allowed kernel and in R_a but not in p^h R_a. This proves coordinatewise necessity even when every other Fourier block is known exactly. For p=2,a=3,h=1 the sharp precision vector in the four native uniformizers is (4,4,6,8), while the seam lengths are (1,2,4). These are different observables. If all coefficients are required to be units, the sharp counterexample still works for h≥2 by adding the same unit tuple: the offending vector lies in p^(h−1)R_a.

## Integral duality identifies the same conductor without determinants

Give R_a its coefficient dot product, namely the T^0 coefficient of f(T)g(T^−1) in the cyclic ring. Its own coefficient basis makes this pairing unimodular. Over Q_p the same form on the Fourier packets is p^(−a) times the sum of Tr(x_j·conj(y_j)), with conjugation ζ→ζ^−1; this follows by Fourier inversion. The dual lattice of O in this pairing is exactly C. Indeed

    z∈O^# iff B(z,O)⊂Z_p
          iff zO⊂R_a^#=R_a
          iff z∈C.

For the middle implication use B(zo,r)=B(z,conj(o)r), which is integral for every r∈R_a because conj(o)r∈O; conversely test r=1. So O/C has a perfect finite pairing and R_a/C is its own annihilator. In particular [O:C]=[O:R_a]². The two copies are the gluing index and its dual, not two separately chosen repairs. This supplies the repeated-prime integral duality mark for this particular finite Fourier chart.

For general order n=p^a u with p∤u, use Z_p[C_n]=Z_p[C_u]⊗R_a. The first factor is a product of unramified blocks from the Frobenius orbits of the u-th roots. Each such block carries an independent copy of the repeated-prime tower over its own unramified base. Different u-blocks have comaximal comparisons; the nilpotent seam and the above precision weights occur only along the repeated-p levels. This is a local support-versus-depth distinction, not an identification with the geometric base of a shtuka.

## Archive draws

- [Distinct-prime hexagon and integral duality square](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/05-knowledge/results/prime_hexagon_duality_square_twin_wheel_20261208.md) distinguishes reorderings at different supports from actual depth at a repeated prime. The present pullback makes the repeated seam explicit as a ring of nilpotents.
- [Real cyclotomic multichart Smith defects](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/05-knowledge/results/real_cyclotomic_multichart_gluing_exact_smith_20261210.md) supplies the reverse monic basis. The new precision statement reads each supported block ideal, not an unlabeled Smith profile.
- [The Golay/Dynkin three-copy comparison](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/04-computation/golay_dynkin_chain.py) is a separate copy-and-glue motif. Here the independent primitive blocks become one integral coefficient lattice only after enforcing the seam, and the self-annihilator identity checks the correct pairing.
