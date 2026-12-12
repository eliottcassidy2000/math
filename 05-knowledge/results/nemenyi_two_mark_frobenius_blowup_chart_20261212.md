# Separate two colliding path marks on one finite-type Frobenius chart

[Hadamard’s finite-type boundary chart](https://github.com/eliottcassidy2000/math/blob/23eb08d63ae5d53a77040721358caf376eeb0d2b/research/absolute_one_path_frobenius_escape_laurent_chart.md#a-finite-type-alternative-keep-the-zero-boundary) allows the distinguished path weight to be zero. The old normalization is not invariant there. A second finite-type model keeps *both* strict transforms invariant, at the necessary price of separating their old collision.

## Construction

Let A be the integer Laurent ring in the arc variables X, P=M+S the marked path polynomial, M the chosen path monomial, and s=−S/M ∈ A. Work first in the ambient chart A[U]. The two marked sections are U=1 (the old normalization) and U=s (the path relation). Their intersection projects isomorphically onto s=1, the old chart P=0.

Take the s−1 chart of the blowup of the ideal (s−1,U−1). Explicitly it is the polynomial Laurent chart A[V] with map to A[U] given by

    U=1+(s−1)V=1−(P/M)V.

Indeed adjoining (U−1)/(s−1) inside the fraction field gives this ring, since U is free and s−1 is nonzero. The strict transforms of the two marks are V=0 and V=1. To see this, first pull back away from s=1, where the ratio is a change of coordinate; then take closures. The pullbacks of the two original equations have the exact factorizations

    U−1=−(P/M)V,        MU+S=P(1−V).

So the old collision has not vanished from the comparison map. It is the whole vertical fibre over P=0 on which the two pulled-back equations vanish, rather than the intersection of the strict marks.

For every positive integer m use the endomorphism X_e↦X_e^m, V↦V^m. These commute exactly, compose by multiplication of m, preserve both strict marks as closed subschemes, and reduce to the absolute Frobenius at m=p in characteristic p. Even the retained original read U is compatible mod p:
    
    ψ_p(U)=1+(s(X^p)−1)V^p ≡ (1+(s(X)−1)V)^p.

No denominator other than the original Laurent units is needed, even at P=0, and this is smooth and finite type over Z. If desired, the monomial chart itself embeds in the projective product of one P¹ per arc and one P¹ for V; the commuting power maps and both strict marks extend there. The comparison U-formula is only asserted on the stated Laurent chart, not as a regular function on that projective product.

## Exactly which information cannot be preserved

If an endomorphism preserves two intersecting mark subschemes, it preserves their scheme-theoretic intersection, by preservation of the sum of their ideals. Hence a lift on any ambient chart that kept the old marks *and their old intersection as a scheme* would induce a lift on that intersection. In the [five-vertex example](https://github.com/eliottcassidy2000/math/blob/829c8c7982aa94dcf15d7f5025a51f7ee314356a/research/chan_pak_five_vertex_frobenius_lift_obstruction.md), that is impossible already modulo 9 for a Frobenius lift at 3. The strict transforms above are disjoint, so they evade that precise argument. In particular our maps are **not** lifts on the old normalized path hypersurface. The exceptional vertical fibre need not be invariant.

This gives a finite-type comparison carrying two stable sections and an explicit, generally non-invariant collision read. It is not absolute-shtuka descent and proves no new ordinary Chan–Pak count.
