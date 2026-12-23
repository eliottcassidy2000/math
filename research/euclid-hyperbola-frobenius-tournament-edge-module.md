# Hyperbola edge module is Frobenius-equivariant at every odd extension degree

Extends the [cyclic tournament-edge module](https://github.com/eliottcassidy2000/math/commit/114b44c72a2480234a07e8b2a7b4c6241ee8f6ef), now directly retaining the field Frobenius. Let q=2^s, s≥3 ODD, take xy=1, and N=T+I on V=F2[F_q²]. Let G=F_q^×⋊Gal(F_q/F2) act by
(a,F^k):(x,y)↦(a x^{2^k},a^−1 y^{2^k}).

**Theorem.** As an F2[G]-module, im N is isomorphic to the permutation module on unordered pairs of F_q, with the natural semilinear G action on field points. The stronger statement for even s is not yet proved here.

## Equivariant homology

The full group has odd order when s odd. Average a linear splitting of the augmentation quotient under G, and choose eigenvariables over an algebraic closure as in the torus proof. They can be selected so Frobenius cyclically permutes each shore's variables: the algebra F_q⊗k is a product of s copies of k indexed by its embeddings, and Frobenius permutes the embeddings. The trace pairing pairs dual variables with matching index. Thus Q=Σu_i v_i is G-invariant. The higher-degree cleanup also works equivariantly under G: at each degree the linear map from homogeneous changes of variables to changes of Q is surjective in degrees≥3 (choose one variable from each squarefree monomial). It is G-equivariant, so average a preimage of the invariant higher-degree term. The coordinate change has identity linear part and preserves the square-zero relations; iterate. Therefore the full group action is retained in the normal form and its homology.

The homology tensor basis chooses one variable u_i or v_i for every i, with torus weight exponent Σ ε_i 2^i (ε_i=±1). Frobenius shifts the i-register cyclically.

## Character formula

For g=(a,F^k), let d=gcd(s,k), including d=s for k=0, and L=(q−1)/(2^d−1). A tensor-basis sign word fixed by the cyclic Frobenius shift must repeat a length-d pattern. The exponent is L(2j−(2^d−1)), j=0,…,2^d−1. The Brauer trace of g on homology is therefore the sum of these roots of unity. If a^L=1, the sum is 2^d; otherwise the geometric sum over roots of order dividing 2^d−1 is 1. Denote that answer by t.

The same number is exactly the number of fixed field elements of x↦a x^(2^k): besides zero, the equation is x^(2^k−1)=a^−1, with 2^d−1 nonzero solutions iff a^L=1. Multiplication by a^−1 on the other shore gives the same t. Thus the character of the carrier V is t², while the homology character is t.

Since N commutes with G, the split short exact sequences imply the character identity χ_V=χ_H+2χ_imN (integer-valued Brauer traces, not division by 2 in F2). Hence χ_imN=(t²−t)/2. Every group element has odd order, so it cannot swap the two members of a fixed unordered pair. The ordinary edge permutation character is exactly binom(t,2). The characters coincide for every group element. Semisimplicity over the algebraic closure and descent over the finite field give the required module isomorphism.

This is stronger than the earlier torus-only result: cyclic field Frobenius is retained along with every multiplicative relabeling, at all odd extension degrees.

## Even-degree evidence, carefully limited

Computed im N invariant dimensions under each nontrivial pure Frobenius power for q=8,16,32,64, by rank N−rank((F^k−I)N), and directly counted unordered pair orbits. Every one of 14 cases agrees:
q8: 10,10; q16: 34,66,34; q32: 100,100,100,100; q64: 348,676,1036,676,348. These dimensions do NOT prove isomorphism for even s, since even-order representations need more than character values and invariant dimensions at group elements. A potential route is an equivariant integral filtration and Jordan lifts across the Frobenius 2-part, rather than repeating the odd-order averaging argument.

## Archive crosslinks
* [Prime-power hyperbola phase limit](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/research/nemenyi-prime-power-hyperbola-phase-limit-law.md): taking a modular realization and keeping the Frobenius action here produces a second, finite-dimensional symmetry register.
* [Triangular fixed tournament controls](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/05-knowledge/hypotheses/HYP-2223-triangular-fixed-tournament-controls.md): formerly numerical tournament arc counts now carry a full semilinear action at odd degrees.
* [Phase Smith best spanning tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/phase-smith-best-spanning-tree.md): named symmetry and integral/module equivalence are kept separate from a chosen physical basis.

This is a small exact characteristic-two Frobenius dictionary; it is not a construction of a global shtuka, nor a proof of Chan–Pak.
