# A monodromy obstruction to every strict multipole amplitude

The [Platonic trace ranks](./exponential-integral-platonic-pole-stabilizer-ranks.md) use a Galois quotient; [the composite Laurent calculation](./exponential-integral-composite-laurent-rotation-trace-kernel.md) works by tracing in stages. A general non-Galois rational phase has one exact rule on its Galois closure. A concrete consequence is that **every rational map with at least two poles and doubly transitive monodromy has zero nonconstant amplitude rank** in the strict pole-order window. No assumption of simple distinct branch values is needed. This is an obstruction to the specific local-trace transfer gate, not to transcendence of arbitrary path integrals.

Work over the algebraic closure k of Q. Let q:P¹_x→P¹_t be a nonconstant separable map, Y the smooth projective curve of its Galois closure, G its monodromy group, and H the stabilizer of one sheet, so k(x)=k(Y)^H. Over target infinity choose an inertia subgroup I of order E (with algebraically closed constants this is the full stabilizer of the chosen point). Put

    W = H⁰(Y, O((E−1) Σ_(P|∞) P))/k.

Let m_U denote the multiplicity of an irreducible representation U of G in W. Among rational primitives A(x) with pole order strictly less than the pole order of q at each pole of q and no other poles, the dimension of the nonconstant directions passing all local residue tests is

    Σ_(U irreducible, U^I=0) m_U · dim(U^H).

This recovers the Platonic square-multiplicity formula when H=1 and Y=P¹, and separates the geometry of the Galois curve (m_U) from the two stabilizer tests.

## Pullback and the local average

The pole order of t on Y at every point above ∞ is E. For any such point above a pole of q of order e, the ramification from Y to P¹_x is E/e. The inequality pole order <E for the pullback of A is therefore equivalent to pole order <e downstairs. H-invariance descends rational functions, and averaging over H makes descent hold equally well after quotienting constants. Thus the strict downstairs window identifies exactly with W^H.

At a chosen point on Y above target infinity, retain the germs of the sheets in the corresponding I-orbit. Summing the I-translates of A gives the orbit trace times its stabilizer multiplicity; the averaging operator is exactly the normalized local trace. Changing the point conjugates I. Asking this average to be constant on its germ is asking for the averaged rational function to be constant everywhere. As in the rational transfer proof, constancy is equivalent to vanishing of all Res(q^m dA) at that pole, since the trace has no positive powers of t and differentiating it reads the entire nonconstant Laurent tail. Hence inside W the live space is the intersection of kernels of the averages for **all** conjugates of I. In U the intersection is G-invariant, hence is U if U^I=0 and zero otherwise. Taking H-invariants now gives the formula.

## Doubly transitive multipole cover

If the permutation action of G on its q-degree fiber is doubly transitive, its permutation module k[G/H] is the direct sum of the trivial type and one irreducible standard type V. This follows, for example, because the inner product of the permutation character with itself counts the two orbits on ordered pairs. By Frobenius reciprocity these are the only two irreducible types with H-invariants.

The trivial representation is never live under an inertia average. The dimension of V^I is the number of I-orbits on the sheets minus one, hence the number of poles of q minus one. In the multipole case it is positive, so neither type can contribute. This proves the complete obstruction, without computing the genus or any m_U. At one pole the same rule no longer vetoes V, in agreement with the ordinary polynomial case.

This also clarifies the [full two-pole trace threshold](./exponential-integral-two-pole-trace-and-semigroup-threshold.md): the full trace can vanish simply because it sees only the global invariant mode. The local gate involves the orbit averages before that last projection. A fixed circle's [prime-averaged forest selector](./chord-prime-hamilton-fourier-even-forests.md) and the [regular switching characteristic-two kernel](./regular-tournament-switching-unique-and-paley-lex-defect.md) give two independent marked-versus-averaged comparisons. Here it is the complete I-orbit partition, not only the count or size of the poles, that enters the non-Galois rank formula.
