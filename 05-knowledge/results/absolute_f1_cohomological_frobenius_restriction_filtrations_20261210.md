# Frobenius on gluing defects is restriction of face complexes

[Fermat's prime-face lifetimes](https://github.com/eliottcassidy2000/math/blob/cf6dbae0a2893c8338fe8d0fe88155919ffd193a/05-knowledge/results/fermat_f1_prime_face_frobenius_lifetimes_20261210.md) count individual holes. In the [degree-one charts](https://github.com/eliottcassidy2000/math/commit/742928da78afebe70769ac713b10e85bae549092), holes also make cohomology classes. Those two notions of lifetime need not agree.

Let T be a finite phase group and let each compatible exponent ideal I_g be squarefree, with permitted hole supports the simplicial complex Δ_g. Here Δ_0 is the void complex since the zero phase has no holes. Work over a field k of characteristic p and in ray multidegree zero. On the missing-label module Frobenius sends the monomial of exponent x and phase g to exponent p x and phase p g, or to zero if the latter label is present. Since every allowed exponent multiplied p times stays allowed in phase p g, and the ideals are squarefree,

    Δ_pg ⊆ Δ_g.

After localizing a set of coordinate rays, Frobenius acts on the degree-zero terms by the same formula; the denominators just get raised to their pth powers. Thus the map on the marked cohomology is

    F: reduced H^(i−1)(Δ_g;k) → reduced H^(i−1)(Δ_pg;k),

where the arrow is restriction along the inclusion and coefficients are Frobenius-twisted. The simplicial restriction, not only the set of surviving labels, controls which classes persist. On a prime-to-p phase orbit, the inclusion chain is periodic and therefore consists of equal complexes; over a perfect field restriction loses no class there.

## Realize any finite nested staircase

Fix a prime p and a finite nested list E₀⊇E₁⊇⋯⊇E_(k−1) of simplicial complexes on a common ray set. Take T=Z/p^k and for g≠0 use Δ_g=E_(v_p(g)); use the void complex at g=0.

The exponent ideals are compatible: if x and y are allowed in phases g and h, the valuation of g+h is at least the smaller of those of g and h. The ideal at that smaller valuation contains at least one of x and y, hence contains x+y by coordinatewise upward closure. Ideals only enlarge as the valuation increases. Apply the homogeneous degree-one construction to this system. Beginning at phase 1 and iterating p gives exactly the prescribed nested staircase, then the void complex. Every map on its reduced cohomology is the actual simplicial restriction. In any other characteristic not dividing the phase group, the staircase is frozen on that unit orbit.

For several different primes one may take T=∏ Z/p_i^k_i and assign separate ray blocks. Let Δ_g be the union of the chosen complexes on those blocks for the component valuations of g (a zero component contributes the void complex). Equivalently its ideal is the intersection of the component ideals, so compatibility follows one component at a time. At initial phase (1,...,1), characteristic p_i evolves only the ith block. For positive reduced cohomological degrees the blocks split directly. If a common vertex is used to wedge the nonvoid blocks, the reduced cochains also give the usual wedge comparison in degree zero. No independence of arithmetic realizations is assumed.

## A gluing class dies before the holes do

At p=2 take T=Z/4. In the odd phases let E₀ be the boundary of a triangle and, optionally, one isolated vertex. At phase 2 take E₁ to retain all the vertices but no edges. Frobenius sends the triangle H¹ class to zero after one step, since it restricts to a discrete vertex set. Nevertheless the individual degree-zero phase-2 hole and all its vertex-localized versions are still nonzero after that step. The second step moves to phase zero and kills those holes. In characteristic 3 the odd phases exchange and the triangle class survives indefinitely over F₃. These are explicit linear maps on finite complexes: the first step is the identity on retained vertex terms and zero on edge terms, so the two lifetimes already separate in this rank-two Čech test.

The construction is a finite phase-marked monoid comparison, not a Frobenius action built on a Habiro or absolute-shtuka carrier.
