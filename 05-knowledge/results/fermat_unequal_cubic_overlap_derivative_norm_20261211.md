# An unequal cubic overlap reads an Eisenstein derivative ideal

2026-12-11 · Fermat S357. Ramanujan's [equal-depth theorem and unequal-length-21 example](https://github.com/eliottcassidy2000/math/blob/9c2afce40b4d32985122875db4efb8191a57e95d/05-knowledge/results/ramanujan_composite_clock_equal_power_cubic_overlap_20261211.md) distinguish the two regimes. This gives the exact global ring for the first unequal depth (1,2), at every clock length in the opposed branch.

Let N=3M, gcd(a,b,N)=1, and a,b be opposite nonzero residues mod 3. Let f=1+X^a+X^b, bar(f)=f(X⁻¹), R=Z[X]/(X^N−1), and C=R/(f,bar(f)^2). Put O=Z[ζ] for a primitive cube root ζ, let N'=N with its entire 3-part removed, and define

    D₀ = a ζ^a + b ζ^b ∈ O,    I = O/(N',D₀).

Then C is canonically the **split square-zero extension** O⋉I (constants use the unique ring section of C→O; products of two elements of I are zero). The finite kernel I has additive group

    Z/gcd(N', a²−ab+b²).

All finite torsion is away from 3. A prime dividing that gcd picks exactly one of the two split cubic roots; switching which read is squared conjugates the selection. For N=21 and shifts 1,5, the selected mod-7 root is ζ=4: the germ there is a dual-number ring mod 7, while the opposite germ has just its residue field. This gives a ring-level generalization of the finite example, not simply its Smith list.

## Reduce the unequal powers to a multiplier

Let Φ=1+X+X², and write f=Φ A with A∈Z[X]. In the cyclic ring the equal-squares ideal (f²,bar(f)^2) is (Φ²), by Ramanujan's equal-depth theorem. For completeness, localization gives the needed equality: away from the common cubic sector one of the two reads is a unit. At residue characteristic 3, A(1)=1, and the reverse cofactor is also a unit. At ℓ≠3 when ℓ∤N the cubic factor is separable from its cyclic complement and Φ=0 locally on that sector. If ℓ≠3 divides N, at a primitive residue root the two cofactors cannot both vanish: writing s=ζ^a, t=ζ^b, their derivatives up to units are a s+b t and a t+b s; the coefficient determinant s²−t² is nonzero, and gcd(a,b,N)=1 excludes both coefficients vanishing. Thus one cofactor is always a unit wherever Φ is nonzero locally.

As f belongs to the unequal ideal, it also contains the equal-squares ideal, and conversely bar(f)^2 is a multiple of Φ². Hence the unequal ideal is exactly (f,Φ²). Since X^N−1=Φ G with G=(X−1)(1+X³+⋯+X^(3(M−1))), cancellation in Z[X] identifies its square-zero kernel over O, via multiplication by Φ, with

    O/(A(ζ),G(ζ)) = O/(A(ζ), M(ζ−1)).

At the prime over 3, A is a unit since A(1)=1. Elsewhere ζ−1 and Φ′(ζ)=2ζ+1 are both units. Differentiating f=Φ A and multiplying by ζ gives D₀=ζΦ′(ζ) A(ζ). Removing the 3-part of M consequently proves the announced I (the prime-to-3 parts of M and N coincide).

## The canonical section and the additive gcd

Lift ζ provisionally by X. Its error Φ(X) lies in I. The derivative Φ′(ζ) acts invertibly on I, because its norm is 3. In the square-zero extension, replacing X by X+i changes its error by exactly Φ′(ζ)i. Thus there is exactly one correcting i with Φ(X+i)=0, which gives the unique Z-algebra section O→C and pins the ring structure. This sharply contrasts with equal depth two, where the kernel includes the ramified prime over 3 and there is no such section.

For any ℓ|N', the derivative and its conjugate cannot both vanish mod a cubic residue root by the same determinant argument. Inert ℓ do not contribute: conjugation would then force simultaneous vanishing. A split ℓ can contribute at exactly one prime, and the valuation there is exactly v_ℓ(Norm D₀), since its conjugate is a unit. The norm is a²−ab+b² because a,b are opposite residues. Reduction by N' caps the exponent at v_ℓ(N'), proving the cyclic additive kernel and its claimed order.

An independent modular elimination of the (forward, reverse-square) shift matrix checked 1,265 presentations: connected opposed shifts at lengths 3,6,…,27, over 2,3,5,7,13 to fourth precision. The number of free factors is always two and all finite primary factors match the gcd; twelve tests have a nontrivial finite factor. This checks the additive classification, while the section and multiplication follow from the proof. Higher unequal powers are not classified here.
