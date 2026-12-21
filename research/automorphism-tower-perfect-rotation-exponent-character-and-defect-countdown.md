# The rotating perfect-core seam has an intrinsic exponent character and a one-step defect decrement

Combine the [perfect-core realization](automorphism-tower-realize-every-paired-seam-by-finite-perfect-core.md) and Euler's [full next-center calculation](https://github.com/eliottcassidy2000/math/blob/0240c57bad4adc0de3563d2b06348cdb8472b7ad/research/euler-perfect-rotation-seam-next-center.md). We refine the field choice so the next center, though retaining its entire height, has a precisely decreased defect in one intrinsic abelianization factor.

Let e≥1, T≥e, p odd, m=p^e. Use the same centrally glued core P from m copies of Q=SL_m(F_q), rotation ρ of outer order m, center ⟨z⟩, and x^{p^T}=z.

## A named exponent, not just its image in the old abelianization
Euler's untwisting proof shows every F∈Aut G has F(x)=b x^v b⁻¹ for some b∈P and v∈U=(Z/p^(T+e))^×, by absorbing the central factor into the exponent. This v is unique modulo p^(T+e): if conjugation by b takes x^v to x^w, first project to G/P to get v=w mod p^T. Thus bρ^v(b⁻¹) is central in P. In P/Z(P), which is a product of m copies of PSL_m(F_q), the image of b is fixed by rotation by v. Since v is prime to m, its coordinates are all equal. A uniform lift of those coordinates commutes with x, and b differs from this lift only by a central element, also commuting with x. Hence x^v=x^w. In particular F↦v is a homomorphism χ:Aut G→U: under composition exponents multiply, because automorphisms carry conjugates to conjugates.

The center of Aut G, by Euler, consists of β_v fixing P and sending x to x^v, with v≡1 mod p^e. χ restricts isomorphically to that principal-unit subgroup C_(p^T). Therefore the entire center injects into (Aut G)_ab. This is stronger than merely surviving as a center.

## Select a finite field to control the defect
For every odd p choose a prime ℓ dividing p+1 whose order modulo p² has p-part p. Such a prime exists: 1+p has order p modulo p², and if all prime factors had order prime to p then their product would also; ℓ differs from p. By the binomial lifting of odd-prime units, for every e the order f=ord_(p^e)(ℓ) has p-part p^(e−1). For e=1 this part is 1. Take q=ℓ^f (rather than an oversized finite field). Then p^e divides q−1 as required for Q's center.

Let f'=f/p^(e−1) and let η be the field automorphism of Q raising entries to ℓ^{f'}. It has exact order p^(e−1) (the field automorphism is faithful on elementary transvection parameters). Its center action is exponent ℓ^{f'}, whose order modulo p^e is p^(e−1). Pick a principal unit v modulo p^(T+e) reducing to ℓ^{f'} modulo p^e and of exact order p^(T+e−1); for e≥2 any such principal lift does this, while for e=1 take 1+p. Define F_v on P by uniform η followed by affine factor relabeling i↦vi mod m, and on x by x^v. The conjugation relation holds by construction, and the power relation holds because η(z)=z^v. Thus F_v is an actual automorphism. Its order is exactly p^(T+e−1): χ detects this order, and the uniform field and factor permutations have orders dividing p^(e−1).

Let A=(Aut G)_ab,p. Project χ to its p-primary part U_p=C_(p^(T+e−1)). It is surjective, with a section given by the abelianization class of F_v. Moreover F_v^(p^(e−1)) fixes P and sends x to x^(v^(p^(e−1))), which generates the full center β. Hence
```
A = C_(p^(T+e−1)) ⊕ K,
Z(Aut G) = C_(p^T),
center→A: 1 ↦ (p^(e−1), 0)
```
in the generator of the first factor selected by F_v. The center has dropped its defect by exactly one, from e to e−1, **but its abelianization coordinate expands by e−1**. The factor is characterized by the intrinsic exponent character, not a hypothetical external compression. For e=1 the center maps isomorphically onto a direct cyclic abelianization factor, and consequently splits off as an actual central direct factor of Aut G. For e>1, the center generator has p-height exactly e−1 in A, since χ prevents divisibility by p^e.

## Scope and transfer
This is a genuine ordinary-Aut step on finite groups, not the marked reset operation. The new source and target heights are unequal, so the iteration cannot simply be identified with G_(T,e−1). It supplies an exact countdown in the deficit and a concrete asymmetric next family to study.

* Recamán marks: modulo p^T the x exponent forgets the center carry, whereas conjugacy retains the full p^(T+e) exponent. The next character is a true marked return.
* Tournament perspectives: affine factor transport provides the same unit in the permutation and the field-chart action, yet the ordinary group gains a taller abelianization rail. The field loop records a named leg rather than just a center count.
* Ferrers and Zeckendorf: the former p^e seam becomes a p^(e−1) seam with excess height retained on one shore. This is a nonsymmetric carry rectangle, analogous to the integral comparison where a common rational height hides a residual Smith defect.
* Absolute shtuka local gluing: one compatible norm condition gives a genuine shared scalar, but the asymmetric integral target remains visible and prevents treating the next rung as a scalar return.

No proof of halting completeness follows yet. The next target is the actual second-step center and how the unequal pair A,Z interacts with the new perfect residual.
