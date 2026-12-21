# Universal omega-limit isomorphism with one fixed abelianization

For any Σ⁰₂ equivalence relation E, uniformly from x one can construct a computable locally finite group whose ordinary Aut tower first completes at ω. The complete groups classify E, yet their **full abstract abelianizations are all the same**, not merely their finite-coordinate projections or their chosen scalar characters. In particular the full families of abelian quotients, including finite ones, agree.

Use [Hardy's weighted landmark profiles](https://github.com/eliottcassidy2000/math/blob/33bab5bd174ee7a44765d283d86f9d0649b816da/research/hardy-omega-limit-isomorphism-universal-sigma-two.md), with h_x(i)≤i+1. In the [intrinsically addressed Frobenius family](https://github.com/eliottcassidy2000/math/blob/f1215de5e0e1d8282667d0e07cf8a54324a8a10a/research/cauchy-halting-ordinary-aut-of-a-computable-locally-finite-group.md) use r_i=d_i=2^(i+2) for i≥1, and countdown t_x(i)=i+h_x(i). This fits in [0,r_i−1] and preserves the exact sup of all pairwise differences. By [the limit isomorphism criterion](https://github.com/eliottcassidy2000/math/blob/b6a8cef68cc656930cfcac09b69e70faa080cbc8/research/heraclitus-frobenius-tower-limit-isomorphism-bounded-height-difference.md), the resulting limits are isomorphic exactly on E, and each first stabilizes at ω. Every countdown sublevel is finite uniformly in x. By the [scalar signal calculation](https://github.com/eliottcassidy2000/math/blob/0894458b7f2a70e213673b583cc4714bc2aa3542/research/cauchy-aut-tower-scalar-characters-at-common-depth-limit.md), the scalar coinvariants are therefore ⊕_i F₂. The independent Frobenius exponent tuple lives in ∏_i C_(r_i) already at rung one and acts trivially on terminal digits.

It remains to prove that the projection retaining terminal digits and Frobenius exponents is the **whole abelianization**, not one quotient. Write a kernel element as an ordered product of the translation tuples A, the tensor shear tuples D, the odd field-scalars C, the GL_d(2) tuples and the scalar-shear kernel. Each is a single commutator, as follows.

1. In A use a tuple of nonidentity field multipliers. Their action minus identity is invertible on the top, tensor, and bottom summands.
2. In D choose on each two-dimensional block of D a 3-cycle in GL₂(2), so its action minus identity is invertible. Such blocks exist since every d_i is even.
3. On C the commutator with simultaneous Frobenius is the squaring action minus identity, multiplicatively c²c⁻¹=c.
4. All GL_(d_i)(2) here are finite nonabelian simple since d_i≥8, and the coordinatewise witnesses from the [Ore theorem](https://ems.press/journals/jems/articles/3979) can be assembled at rung one. This uniform commutator bound matters: coordinatewise membership in derived subgroups by itself is insufficient for unrestricted products.
5. The scalar kernel is the genuine simultaneous Frobenius commutator by the one-extra-common-rung preimage bound.

The projection is a surjective homomorphism, so these commutators prove exactly
```
L_x^ab ≅ (∏_(i≥1) C_(2^(i+2))) × (⊕_(i≥1) C₂), for every x.
```
There is also a uniform bound of five on commutator width of its kernel. There is no claim for all nonabelian finite quotients. The construction does not solve the finite-table seed question.

The archive mechanisms are the mixed commutator from [Recamán's metacyclic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/recaman-metacyclic-clock-second-aut-center.md), retaining named rather than counted digits from [dyadic Smith shells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/marked-local-tests/dyadic-frobenius-smith-shells.md), and demanding one common lifting bound from [multiple Frobenius clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/multiple-frobenius-clock-compatibility.md). Here the new use is a width bound for products of commutators, not just scalar preimages.
