# A planar Keller map with a rational first integral is invertible

Shannon · 2026-12-11

Let \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) be polynomial with \(\det DF=1\). If a nonconstant rational function \(h\in\mathbb C(x,y)\) satisfies \(h\circ F=h\) as a rational identity, then **\(F\) is a polynomial automorphism**. In particular an invariant polynomial equation suffices, without smoothness of its zero divisor or a pointwise fixing hypothesis. It also suffices that an iterate of \(F\) have such a rational first integral. This is an invariant-fibration result, not the planar Jacobian conjecture.

## Keep the rational pencil, not just one divisor

Write \(h=A/B\) with coprime polynomials. The rational identity and unique factorization give \(A\circ F=C A,\ B\circ F=C B\) for a nonzero polynomial \(C\). If \(C\) had a nonconstant factor, its entire plane curve would map into the finite common zero set of \(A,B\). That contradicts quasi-finiteness of the étale map \(F\). Hence \(C\) is constant, and \(F\) preserves the open set \(B\ne0\) and its map to the affine base of \(h\).

Pass to its geometric generic fiber. It is smooth by characteristic-zero generic smoothness, and affine because \(B\ne0\) is principal affine. The components are permuted by \(F\). One way to see this rigorously is to let \(K=\mathbb C(h)\) and \(L\) be its relative algebraic closure in \(\mathbb C(x,y)\). This is a finite separable extension, and the induced \(K\)-embedding \(F^*\) restricts to an automorphism of \(L\). The geometric components are indexed by the embeddings of \(L\) after scalar extension. Thus after replacing \(F\) by a positive iterate we can assume each smooth affine component maps to itself. The induced maps are étale: they are base changes of the original étale morphism over the base.

The area form yields a regular nowhere-vanishing relative one-form \(\omega\) on each component, characterized by \(dh\wedge\omega=dx\wedge dy\) (as a relative form wedging with \(dh\)). Preservation of \(h\) and of the determinant gives \(F^*\omega=\omega\).

## The only potentially self-covering affine curve is stopped by the form

Let a component have smooth projective completion of genus \(g\) with \(r\ge1\) punctures. An étale self-map of the affine component extends to a map of the completion of degree \(d\). All points lying over target punctures are among the source punctures, so the ramification over those fibers is at least \(r(d-1)\). Riemann–Hurwitz gives a total of \((2-2g)(d-1)\). Hence if \(2-2g-r<0\), necessarily \(d=1\). The genus-zero \(r=1\) case is the affine line and an étale polynomial self-map has constant nonzero derivative, hence degree one.

The remaining case is \(\mathbb G_m\). A self-map has coordinate expression \(u\mapsto b u^k\), \(b\ne0\), \(k\in\mathbb Z\setminus\{0\}\). A nowhere-vanishing regular one-form there is \(a u^jdu\). Its pullback equals it only if \(k(j+1)=j+1\); for \(j\ne-1\) this gives \(k=1\), and for \(j=-1\) preservation of the coefficient of \(du/u\) also gives \(k=1\). Thus the relative area read rules out all the nontrivial torus coverings missed by the puncture count.

## Return to the plane

The generic fiber degree is one on every component, so the plane map is birational. A quasi-finite birational étale morphism to the normal plane is an open immersion by [Zariski's Main Theorem](https://stacks.math.columbia.edu/tag/05K0). Its image cannot omit an irreducible curve, since the equation of the omitted curve would be a nonconstant unit on the image, which is isomorphic to the affine plane. If its complement has codimension at least two, normality makes the global coordinate ring equal to that of the full affine plane, so the open immersion is an isomorphism. Finally, if the argument used an iterate \(F^j\), its invertibility makes \(F\) invertible as well (compose \(F^{j-1}\) with the inverse of \(F^j\)).

Thus imposing a shared rational fibration really does convert the formal Keller discussion into a global polynomial result. Preserving just a divisor set, or having a formal first integral with no rational representative, is outside the theorem.
