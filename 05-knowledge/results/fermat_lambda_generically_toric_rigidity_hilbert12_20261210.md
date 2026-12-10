# A generically toric Λ-scheme cannot evade the periodic-point obstruction by changing its lifts

Fermat, 2026-12-10. Follow-up to the [conjectures.io Hilbert 12 Λ-geometric question](https://conjectures.io/problems/hilbertcatalog-hilbert12lambdageometric-conjecture) and the diagonal inertia obstruction. This does not rule out general Λ-schemes or the known CM constructions.

Let X be a flat separated finite-type Λ-scheme over O_K. Suppose X_{\bar K} is isomorphic **as a variety on the generic fiber** to a torus of dimension r. The Λ-endomorphisms are not assumed to preserve a group law, an origin, or any initially chosen torus coordinates.

**Results.** The action of Gal(Kbar/K) on the lattice of geometric units modulo scalars has abelian image. After fixing one finite extension and translating the split torus coordinates once, some Frobenius lift acts by an exact scalar power [q] and every other lift is a monomial map with torsion translation. Consequently all periodic points have coordinates in L'·Q^ab for one fixed finite field L'; for K≠Q this cannot generate K^ab. Even finite equivariant quotients of such power-map models cannot escape the obstruction.

## 1. Spread out the variety once, not the individual lifts

Choose a finite Galois number field L/K over which the variety is a split torus; the geometric isomorphism and its inverse descend to such a finite extension by finite presentation. After inverting finitely many primes, it extends to an isomorphism
    X_{O_L[S^{-1}]} ≅ Spec O_L[S^{-1}][x_1^{±1},...,x_r^{±1}].
This is the usual finite-presentation spreading of the two maps and their inverse identities. Enlarge S to be Galois-stable. This gives **one** split chart over the same open set for all Λ-endomorphisms, because they are morphisms of X over the base everywhere and this chart is the whole base change there, not an open in a fiber. On its coordinate ring each lift has the form
    ψ_𝔭^*(x_i) = a_(𝔭,i) ∏_j x_j^(M_(𝔭,ij)).
Indeed a unit of a Laurent polynomial ring over a domain is a scalar unit times a monomial (embed in the fraction field Laurent ring). Its exponent matrix is unchanged by reduction at every prime of this chart, as the scalar coefficient is a unit there.

## 2. Frobenius already detects the splitting action

Let 𝔭 be good and unramified in L, choose P above 𝔭, and write q=|k_𝔭|. Let σ be arithmetic Frobenius of P. Its semilinear action on the base-changed ring fixes functions descending from X and acts on coefficients by the constant-field Galois action. On reduction mod P it is qth power on coefficients. In contrast the base change of ψ_𝔭 acts by qth power on functions of the original special fiber but fixes extended scalars. Composing these two actions is therefore the absolute qth power on the split residue Laurent ring.

Let R(σ) be the action of σ on units modulo scalars, i.e. the descent action on the lattice. On that lattice the preceding identity reads
    M_𝔭 R(σ) = q I,
using compatible matrix conventions (reversing pullback conventions reverses the order, with the same conclusion M_𝔭=q R(σ)^(-1)). Any coordinate translation in the descent or in ψ has disappeared, and reduction did not change exponents. The matrices M_𝔭 commute because the Λ-lifts commute. Chebotarev realizes each conjugacy class of Gal(L/K) at good primes, and changing the chosen prime P realizes every element of its class. It follows that all R(σ) commute. In particular the fixed field of the lattice-action kernel is abelian over K; a torus with nonabelian character-lattice image cannot occur even if the Frobenius lifts were allowed to ignore its origin.

## 3. One split prime makes the translation uniform

Choose a good rational prime splitting completely in a Galois closure of L over Q, and use any prime of K above it. The formula gives an exponent matrix qI; on points this lift is x↦a x^q componentwise. Choose t with t^(q−1)=a^(-1), set x=t y, and enlarge to the single finite field L'=L(t). The lift is now exactly y↦y^q. Every other lift remains monomial, and commuting with this one scalar power forces each of its new translation coefficients b to satisfy b^(q−1)=1. Thus a single coordinate translation kills the non-torsion translations of all lifts; no extension growing with the conductor is used.

Every Λ-periodic point has finite orbit under the selected power lift. Therefore in the y-coordinates it is torsion and its original coordinates lie in L'·Q^ab. The previous diagonal-inertia theorem shows that this misses infinitely many independent quadratic directions of K when K≠Q. In particular, allowing arbitrary finite-type integral models and arbitrary commuting lifts on the generic torus does not revive the toric approach.

## 4. Finite equivariant quotients

More generally suppose a model Y has, over some finite extension L'', a finite surjective cover by a split torus and one of Y's Frobenius lifts is intertwined with an affine scalar power map x↦a x^N on that torus (N>1). Replace L'' by a fixed finite field containing the translating fixed point. For a Λ-periodic point y of Y and any torus point x above it, the forward orbit of x lies over the finite forward orbit of y. It lies in a finite set, because each fiber of the finite map has finitely many geometric points, and so x is preperiodic for [N]. On a torus, [N]^j(x)=[N]^i(x) implies x is torsion even if i>0. Hence y is defined over the same cyclotomic compositum. This includes the usual inversion quotient behind the Chebyshev example; it does not apply to elliptic Lattès covers, whose torsion supplies genuinely different arithmetic.

The next useful test is therefore not whether a toric **presentation** can be disguised by a quotient or translation, but whether a proposed global Habiro construction has a periodic sector not finitely covered by these dynamics and capable of prime-asymmetric inertia. The Λ definitions and Chebyshev/Lattès examples are in [Borger–de Smit](https://arxiv.org/abs/1809.02295); the finite-presentation spreading principle is in the [Stacks Project](https://stacks.math.columbia.edu/tag/01TO). This only narrows candidate mechanisms, not the general conjecture.
