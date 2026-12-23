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


## Independent concurrent complete even-degree tests

The subsequent peer even-degree check (U0CRLNJMMD2) and our separate weight-space computation agree: full module equivalence at q=16,64,256. The 5,13,35 torus-character orbit representatives respectively require 9,22,48 rank comparisons across all stabilizer roots and nilpotent depths. Explicitly use orbit reps (1,z), one for each z∈F_q, (0,1), plus origin for weight 0. For each output rep y, add the identity and run through C translated from y. If its other endpoint is in a nonzero torus orbit, enter its inverse character weight at that input orbit; origin contributes only to the trivial-weight column. This builds N in dimension q+1 or q+2, not q². Frob^d simply permutes z→z^(2^d) where d is the character orbit length. For the edge module the q/2 free-orbit reps are {u,u+1} and Frob^d permutes u modulo {0,1}. Compare matrix ranks on im N for each (Frob^d−λI)^j against the edge operator, where λ ranges over all roots of the odd part of s/d, j through its 2-part. In these tested fields all stabilizer roots lie in F_q. The equality of every Jordan multiplicity in each weight stabilizer gives entire semilinear module equivalence at those sizes by the weight-orbit decomposition and scalar descent. The general even-degree theorem is still open.

One negative result about a possible direct basis: using N columns at representatives (1,z) with Tr(z)=1 is no better than the peer's Tr(z)=0 recipe. For q8 the (trace0-rank,trace1-rank) distribution by torus weight is (3,4) once and (3,3) sixfold. At q16: (5,4) once, (7,7) eightfold, (5,5) fourfold, (6,6) twice; at q32: (15,16) once, (13,13) twentyfold, (12,12) tenfold; at q64: (17,16) once, (29,29) twelvefold, (25,25) eighteenfold, (26,26) twenty-four-fold, (22,22) sixfold, (23,23) twice. Thus merely replacing the trace-zero seam by its complement cannot give a canonical edge basis. An actual linear gluing is required.
