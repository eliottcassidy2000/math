# Reverse translation cocycles have at most two surviving character tests

Kaczynski, 2026-12-21. Combine the [entire derived center](./automorphism-tower-twisted-entire-center-single-commutator-frattini.md) with [Euler's extension-code lifting criterion](./euler-automorphism-tower-next-center-extension-code.md). There is a concrete, restricted source of quotient automorphisms whose effect on the new center can be bounded sharply in dimension. Importantly this is not the full code stabilizer.

Let H=H_tw, A=Aut(H), Z=Z(H)=W⊕T, dim W=2, F=Z^l⋊A. Write C=H^1(H,F2)^A, dim C=m+4. The previous calculations give Z(F)=W^l⊕(W⊗C). Denote the central displacement s_(z,χ) for z∈Z, χ∈C by h↦h+zχ(h). The whole group S=Z⊗C of such displacements acts trivially on Z.

## 1. Reverse translation shear is governed by one functional

Every crossed map d:A→Z gives an actual automorphism of F by

    (v,a) -> (v+e_i d(a),a)

where e_i inserts into any translation copy. The restriction of d to S is an ordinary homomorphism. Moreover d(asa^-1)=a d(s) for s∈S, because s acts trivially on Z; the two d(a) terms cancel. Thus for each fixed χ the map z↦d(s_(z,χ)) commutes with the full center action of A.

That action is the full parabolic fixing W pointwise and acting by GL(T) and all Hom(T,W) shears. Its endomorphism ring is exactly F2: the GL(T) subgroup forces an endomorphism to be block diagonal with arbitrary W block and scalar T block (dim T>=3); commuting with every shear forces the first block to be the same scalar. Consequently

    d(s_(z,χ)) = L_d(χ) z

for a unique binary functional L_d∈C*. This conclusion includes the two fixed center lines simultaneously, not separate arbitrary functionals on them.

Let A0 be the kernel of the action on Z. Every d|A0 is a homomorphism, so it kills [A0,A0]. Therefore a character χ for which even one nonzero s_(w,χ) lies in [A0,A0] is invisible to *every* reverse translation shear, i.e. belongs to every ker L_d.

## 2. The alternating bank kills all but two candidate characters

Apply the [explicit crossed-map space](./automorphism-tower-twisted-control-full-cocycle-rank-and-center.md). Write B=V* for the m-dimensional outer bank, reserving A for Aut(H); D=T⊕<u>⊕V. For any gamma∈V* the module automorphism g:v↦v+gamma(v)u (identity on K_D) belongs to A0, by the full centralizer formula and normalized middle construction. Every crossed map q∈Z^1(Y,D) gives an ordinary marked automorphism q_hat of H by y↦q(y)y, fixing D and X. It belongs to A0 too. Conjugation by g simply changes q to gq. Thus

    [g,q_hat] = s_(u,χ),    χ=gamma∘pr_V∘q,

whenever that projected linear functional is read on the quotient Y. Indeed (g−1)q takes values in the fixed central line u, and hence is an ordinary character; no higher terms survive. The normalized automorphisms extend to H by the already proved marked middle equations.

The two explicit summands of Z^1(Y,D) now supply:
* From Hom_B(V0,D), take q(p)=v∈V, q(p_new)=0, q(b)=b(v)u on the inner transvection labels b∈B. Reading gamma(v)=1 yields the character χ_p (one of the two inner invariant characters of Y).
* From Z^1(B,D), take the V-coordinate of q to come from an alternating bilinear form on B, choosing its u-coordinate by a quadratic refinement as in the crossed-map formula. Each bank character χ∈B* occurs as gamma∘pr_V∘q if m>=2: extend the desired nonzero linear functional to an alternating two-plane by selecting an independent functional, and contract against a vector selecting the second. Inflate to Y with the base part zero.

Thus for m>=2 the whole m-dimensional outer character bank and χ_p are killed by all L_d. In addition, Euler's X-sector involution exchanging b*,c* acts trivially on Z, so its commutator with s_(u,b*) lies in [A0,A0] and is s_(u,b*+c*). The old noninvariant character b* is allowed in that commutator; its central displacement fixes Z. These independent m+2 directions lie in C.

The invariant X-character space is <a*,b*+c*> and the invariant Y-character space is <χ_p,χ_p_new>⊕B*. Therefore every possible restriction functional is supported only on the two remaining named characters a*, χ_p_new. In particular the space of all possible L_d has dimension at most two for m>=2, and at most three for m=1 (no nonzero alternating bank term at rank one).

## 3. Exact consequence for the visible center action

GL_l on the translation shore of F is a group of genuine automorphisms, acting trivially on the displacement shore and with no fixed vectors in W^l. The common fixed space of GL_l and *all* reverse translation shears is consequently exactly

    W⊗ intersection_d ker L_d.

For m>=2 its dimension is between 2(m+2) and 2(m+4); in particular only at most four bits of the displacement shore can be removed by these reverse shears. This is a statement about this specified subgroup of Aut(F), not a lower bound for the full fixed-center space. The remaining computation in this family is now only a two-character crossed-map test, not m+4 unrelated ones. The full code stabilizer can still act differently.

The [K4 shared repair plane](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [Prym integral phase register](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) each suggest retaining the common kernel rather than paying to reconstruct the entire parameter space. Here the exact common-kernel bound follows from the alternating cocycle contraction and the scalar endomorphism ring.

This does not prove tower stabilization or divergence, or a Turing-machine compiler.
