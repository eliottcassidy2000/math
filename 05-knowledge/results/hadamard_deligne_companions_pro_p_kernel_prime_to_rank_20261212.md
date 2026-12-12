# Deligne companions: prime-to-rank descent across a pro-p normal kernel

From the [normal-variety companions prompt](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/main/deligne-companion-conjecture.md). This proves a restricted descent theorem for smooth modifications. It does not prove the general conjecture.

## Normal-subgroup lemma

Let Y be smooth and connected over a finite field of characteristic p. Let {ρλ} be an absolutely irreducible compatible system of étale representations on Y of rank r and finite-order determinants, at all finite coefficient places λ not above p. Let N be a closed **normal** pro-p subgroup of π₁(Y). If ρ at one coefficient place kills N, then, at every coefficient place,

- the image of N is central in the connected arithmetic monodromy group;
- it is a finite abelian p-group of exponent dividing the p-part of r.

In particular all companions kill N if p∤r. The same conclusion of triviality holds for any finite normal N of order coprime to r.

Proof. At a place of residue characteristic ℓ≠p choose an invariant local lattice (compactness); the first congruence subgroup is pro-ℓ, so the compact pro-p image of N injects into the finite residue image. For finite N, finiteness is immediate. By [D’Addezio's Theorem 4.1.1](https://arxiv.org/pdf/1711.06669#page=23), the kernel of the component-group quotient of π₁(Y) is the *same subgroup* at every place, not just an abstract isomorphism between component groups. At the initial place N is killed outright. Therefore its image at each place lies inside the neutral component Gλ°.

A finite normal subgroup of an algebraic group centralizes the connected component: conjugation by a connected group into the finite permutation group of its elements is trivial. This applies here because ρλ(N) is normal in the dense image of π₁(Y), hence its finite closed subgroup is normalized by the whole arithmetic monodromy group. Furthermore Gλ° is semisimple: the absolutely irreducible finite-determinant object is untwisted, so [D’Addezio's Theorem 3.4.7](https://arxiv.org/pdf/1711.06669#page=18) gives a unipotent radical in the sense of the maximal connected solvable normal subgroup; irreducibility kills the unipotent radical. Thus any irreducible summand of the restriction to Gλ° has trivial determinant as an algebraic character. The original representation is irreducible, Gλ° is normal, and the summands' isotypic classes form one orbit under the full group. Their common dimension d divides r. On each summand, Schur's lemma makes ρλ(N) scalar and the determinant then gives scalar order dividing d. This bounds the exponent of the group itself since the direct sum is faithful. ∎

The distinction from the open-normal-subgroup condition in [D’Addezio's normal-variety paper](https://doi.org/10.5802/crmath.527) is that finiteness is only required of the disappearing subgroup's image, not of the whole geometric monodromy. No connectedness of the original arithmetic monodromy is imposed.

## A geometric corollary including the singular Frobenius polynomials

Let f:Y→X be a proper birational morphism of connected varieties over the finite field, with Y smooth and X normal. Assume f induces a surjection on étale fundamental groups with pro-p kernel N. Assume also that each closed-point fiber contains a geometrically irreducible component defined over its residue field (or, more generally, that the fiber has points over every sufficiently large residue-field extension). Then Deligne's companions assertion holds for all irreducible finite-determinant sheaves on X of rank prime to p, with coefficient fields given by a **single** finite enlargement.

Indeed, pull back the given sheaf to Y; it remains absolutely irreducible. Smooth companions with one coefficient field are available by [the smooth theorem in D’Addezio, §3.7](https://arxiv.org/pdf/1711.06669#page=22). The lemma kills N at every λ and hence descends the entire system as continuous representations through the profinite quotient, over the same local fields.

To check the characteristic polynomials on the singular locus, fix a closed x. If Y_x has a point over k(x) of extension degree m, compare that point's Frobenius in the two pulled-back systems: it gives equality of the characteristic polynomials of the **m-th powers** of the two Frobenius matrices at x. This holds for all large m by the fiber hypothesis (Lang–Weil gives it for a geometrically irreducible component defined over k(x)). At one such m the eigenvalues themselves are algebraic, since their m-th powers are algebraic. View them in a common algebraic closure with embeddings extending the coefficient embeddings. Equality of power sums for all large m determines the original multisets: subtract, group distinct nonzero eigenvalues and use the Vandermonde system on consecutive powers. Thus the descended sheaves really are companions at x, not just on the smooth open. Enlarge the coefficient field once to include the given X trace field as supplied by Deligne (if the smooth system did not already come with it).

## Boundary and a concrete next test

If p divides r, the proof leaves a central group of p-power order; using only adjoint data would erase precisely this obstruction. Even with p∤r, geometric connectedness of a fiber alone is not a substitute for the statement about extension degrees: a Frobenius orbit of components may not reveal the missing powers. The next geometric test is to locate a class of genuinely singular modifications for which the **normal closure** of the geometric fiber monodromies is pro-p after removing known uniform pieces. Knowing the individual fiber groups are pro-p does not, by itself, make their normal closure pro-p.
