# Minimum trace marks for arbitrary unramified orders

This extends the [unequal monomial-order theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/23cce5ec1a4aa6737d4cff3d7316187a669d98d4/notes/unequal-witt-order-context-trace-lanes-and-minimum-mark-bank.md) without a monomial basis. The exact count depends on the head algebra acting on the top surviving layer. Normalizing every mark to trace one has a binary split exception.

Let R=W(K) for finite K, B a finite product of unramified finite étale R-algebras, A a unital R-subalgebra of B, and A_n its image mod p^n. The head E=image(A→B/pB) is a finite reduced K-algebra, hence ∏E_i for finite fields. Identify p^(n−1)(B/p^n B) canonically with B/pB, and let S be the submodule corresponding to the part lying in A_n. It is an E-module. Decompose S=⊕S_i and set b_i=dim_{E_i} S_i and b=max b_i. In fact S contains E by multiplying by p^(n−1), so b_i≥1.

A mark λ∈B reads Tr_(B/R)(λx) mod p^n. To distinguish every x∈A_n under all future products from A_n, **exactly b marks** are necessary and sufficient. They can all be trace-one, except when K=F₂, all E_i=F₂, their number is even, and b=1. In that case the exact trace-one minimum is two.

## Proof

Invisible differences form an ideal. Any nonzero such ideal contains a vector killed by p, by taking the last nonzero p-multiple of one of its elements. These vectors lie in the ambient top layer, whose part in A_n is S. A future context acts there just through its head e∈E. Thus it suffices and is necessary to distinguish S under head multiplication.

Modulo p a mark restricts to a K-linear functional on S. Such a functional has uniquely the form Σ_i Tr_{E_i/K}(f_i(z_i)) for E_i-linear f_i:S_i→E_i, by the perfect separable trace pairing in each component. Every one is realized by a weight: extend the functional to B/pB and use the ambient étale trace pairing, then lift. Head multiplication includes the individual component idempotents and their field multiples. So a bank succeeds iff the f_i jointly separate each S_i, which is exactly the requirement that the matrix of those rows have full column rank b_i. This proves the unrestricted count.

For trace-one constraints, choose bases of S_i starting with e_i, the head idempotent itself. In the b×b_i matrix of each component the first column v_i must be nonzero, and any such choice extends to a full-column-rank matrix. Trace one in every mark means Σ_i Tr_{E_i/K}(v_i)=1⃗. The equation is needed only modulo p: a lift with trace 1 modulo p can be divided by its unit trace in R.

If some E_i/K is nontrivial, its trace realizes every scalar on a nonzero element, including zero; that component can supply the residual vector with nonzero entries upstairs. If all E_i=K and |K|>2, choose nonzero scalars summing to 1 (the last two can realize any remainder). If all are F₂ and the number of components is odd, take all first columns equal to 1⃗. If there are an even number and b≥2, take all but two equal to 1⃗ and the last two complementary nonzero vectors. With an even number and b=1 every v_i is forced to be 1, so normalization is impossible. Two rows restore the preceding construction. This obstruction is absent for unrestricted marks.

**Controls.** The monomial head-coset count is the single-field-head instance dim_E S. For A=B=Z₂×Z₂, (1,1) separates all elements with future products but does not have trace one, and a single trace-one mark cannot see both components. The two component weights (1,0),(0,1) attain the normalized optimum. This count is neither total rank nor the degree of an inverse fitted to the occupied addresses.

## Archive and released boundary

[Inclined socle first reads](https://github.com/eliottcassidy2000/abstract-structures/commit/d4ae1acacc4aea1858a70808295bef13f5961bf9) suggested testing the last surviving scalar layer; [translations: normalized trace vs marked multiplication](https://github.com/eliottcassidy2000/translations/commit/660fe32beb949e95b4a32e72568e50e3f8d9b490) suggested using a context ideal, rather than a linear kernel alone; [each-problem's nested-span inverse](https://github.com/eliottcassidy2000/each-problem/commit/2ffa135411bb6148c7edd56e1b72c5577e429e38) motivates not charging inactive lanes. The [numerology singleton inverse](https://github.com/eliottcassidy2000/numerology/commit/74b5f61c84c500f4afddf9b23c2e72a9bcdcc3ad) is only a provenance jump.

The [released scalar descent](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/Elimination/W/WittEliminationScalarDescent.lean) chooses one coefficient functional, not a bank separating all contexts. The finite étale ambient premise is not asserted for the released nilpotent T=0 box. This is a same-prime observer model.
