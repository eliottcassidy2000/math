# What all unmarked tame Tate modules remember

**Result.** Fix the base ℚ_p. Write a split Tate parameter uniquely as q=p^m ω u, with m>0, ω∈μ_(p−1) the Teichmüller unit, and u∈1+pℤ_p. For each coefficient prime ℓ≠p keep the full integral Galois module T_ℓ(E_q) and its Weil pairing valued in the *fixed* target ℤ_ℓ(1), but give the cyclotomic line no chosen generator or pointwise label. For two parameters q,q′ the entire families are isomorphic, coefficient prime by coefficient prime, if and only if
```
ω′=ω     and     m′/m ∈ p^(2ℤ).
```
There is no condition on either principal unit. Thus these data retain the prime-to-p part of m and the parity of its p-adic exponent, but not the exponent itself. If the pairing is forgotten (or allowed to scale independently by a unit), replace p^(2ℤ) by p^ℤ.

This is intermediate between [Kaczynski's unmarked torsion-diagram obstruction](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) and [Euler's pointwise-labeled tame rail](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587), which reads m at one coefficient prime across all depths. The input is [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf). The [eñe construction of the big Witt ring](https://arxiv.org/abs/2606.01395) motivates comparing the compressed trace readout with the comparison object before forgetting its incidence structure; the calculation below is on the comparison object, not on the multiplicative ghost coordinates.

## One coefficient prime

The Tate exact sequence is 0→ℤ_ℓ(1)→T→ℤ_ℓ→0. Its extension class in H¹(G_p,ℤ_ℓ(1)) is the Kummer class of q, so in the inverse limit of ℚ_p×/(ℚ_p×)^(ℓ^n) it is (m,ω_ℓ), where ω_ℓ denotes the ℓ-primary Teichmüller component. The principal units are ℓ-divisible and leave no class. Over inertia the sequence is unipotent, and for a tame element γ the map γ−1 has image m·t_ℓ(γ) times the cyclotomic line, for the tame character calibrated at p. In particular some such image is nonzero; its saturation is that line. Thus an abstract integral Galois isomorphism must preserve the line and scale it by a unit a, while scaling the quotient by a unit d.

In a pair of symplectic bases (with the same generator in the fixed pairing target), the change of basis has determinant ad. With pairing preserved, d=a^(−1). The off-diagonal entries of the two Galois representations obey the cocycle change-of-basis equation: the target extension class must be a/d times the source class, up to a coboundary. Conversely that relation of classes gives an upper triangular integral conjugator with diagonal a,d, hence a symplectic conjugator when d=a^(−1). Therefore the necessary and sufficient single-prime test is
```
m′=a²m in ℤ_ℓ,   ω′_ℓ=ω_ℓ^(a²),   a∈ℤ_ℓ×.
```
In particular the monodromy coefficient without a generator is a square-unit orbit, not an unrestricted unit orbit; the Weil pairing ties together the two changes of basis. Forgetting the pairing removes this tie.

## Assemble the coefficient primes

The inertia equation gives v_ℓ(m′)=v_ℓ(m) for all ℓ≠p, so the positive rational ratio is p^j for an integer j. A coefficient prime ℓ≠p at which p is not a square forces j even. For p=2 take ℓ=3. For odd p, choose a positive odd A≡1 mod 4 in a nonzero nonsquare residue class modulo p. Quadratic reciprocity gives (p/A)=(A/p)=−1 for the Jacobi symbol, so an odd prime divisor ℓ of A has (p/ℓ)=−1. This argument needs no density of prime progressions.

Conversely p^(2i) has square root p^i in every ℤ_ℓ×, ℓ≠p. Its action on μ_(p−1) is the identity because p≡1 modulo p−1, including for negative i where the exponent is interpreted as a unit modulo p−1. The single-prime test therefore preserves exactly ω and proves sufficiency. The same argument without requiring a=d^(−1) allows any integer j and still fixes ω. With an independent read of the integer v_p(m), the polarized family reconstructs m exactly; the [wild probe](https://github.com/eliottcassidy2000/abstract-structures/commit/6324750303b83fa67db7064dc1f57995cc4748dc) can supply that valuation.

## Finite coefficient sets cannot replace the family

Let S be any finite set of coefficient primes different from p. Choose an integer R>1 congruent to 1 modulo p(p−1)∏_(ℓ∈S)ℓ. For fixed ω,u, the thicknesses mR^(2j) for j≥0 give isomorphic polarized T_ℓ for every ℓ∈S at *all* depths, because R^j is an allowable a and acts trivially as required on ω. They also have the same v_p(m). This is a finite-coefficient obstruction different from Euler's finite-*level* obstruction: arbitrarily high precision at those coefficients does not resolve it.

## A local test for an arithmetic gluing definition

In rank two the intrinsic polarization makes the extension coefficient transform by the **square character** of the change of generator of the monodromy line. A coordinate-free gluing formalism ought to retain that line and its monodromy map, not just conjugacy classes or traces. Even the collection of all these polarized local rails is p-square blind without extra information. This separates what is recovered by a polarization, by a pointwise label, and by a genuinely different local probe. No global height estimate or absolute shtuka is constructed.

Three archive transfers: [golden two-reservoir probes](https://github.com/eliottcassidy2000/math/commit/5a75768d9f31871633264074445fa6c81b46d4b7) separate an output from the pair of hidden input coordinates; [aliquot recoverable frames](https://github.com/eliottcassidy2000/math/commit/7300c1ed07f6469d57b32a69d6ffbc3a013a651c) connect recoverability to retaining a marked two-port frame; [Moore/CM detector comparison](https://github.com/eliottcassidy2000/math/commit/c4f741e8b51b31b728489d57194db634d17827b2) motivates separating a detector's arithmetic precision from the geometry it purports to distinguish. These are analogies, not imported implications.
