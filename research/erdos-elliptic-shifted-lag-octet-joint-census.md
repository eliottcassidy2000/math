# Shifting two lag quotients by sixteen leaves exactly one shared square mark

The [single-quotient Frobenius census](https://github.com/eliottcassidy2000/math/blob/4782a4a024b49c9b537b592a9044ea9896eebd24/research/erdos-elliptic-all-generic-lag-octet-frobenius-census.md) counts all rational values of \(B=(h-h^{-1})^2+16/(h-h^{-1})^2\) by their named octet class. Here compare the class of \(B\) with the class of \(B+d\), excluding exceptional values on either side. Work over \(\mathbb F_p\), \(p>3\).

- If \(d\ne0,\pm16\), any pair of classes \(C,D\) occurs \((|C||D|/64)p+O(\sqrt p)\) times, uniformly in \(d\). The joint cover has genus 33.
- If \(d=16\), the second square mark of the second octet must equal the first square mark of the first: \(\chi((B+16)-8)=\chi(B+8)\). This is the **only** compatibility restriction. Compatible pairs occur \((|C||D|/32)p+O(\sqrt p)\) times; incompatible pairs never occur. The joint cover has genus 9. For \(d=-16\) reverse the order.

These are whole-chart laws, not joint distributions conditioned on extremal traces or BSD statements.

## Why there is only one shared field

The single named cover is a dihedral degree-eight map, ramified at \(\infty,8,-8\) with indices \(2,2,4\), respectively. All deck transformations are defined over the ground field. For generic shift the two function fields can intersect geometrically only in a tame Galois cover ramified at infinity. Riemann–Hurwitz excludes a nontrivial one: for a degree-\(n\) Galois cover ramified at at most one point the right-hand side is at most \(-n-1<-2\) if \(n>1\).

For \(+16\) the common branch points are \(\infty,-8\). Every nontrivial tame Galois cover of the projective line ramified at at most two points is totally ramified at both: by Riemann–Hurwitz, \(n/e_1+n/e_2\le2\), forcing both indices to equal \(n\). Here any common field therefore has degree at most two, from the shared index at infinity. The function \(\sqrt{B+8}\) is in both covers by the explicit square-root marks, so it is exactly the intersection, over the ground field as well. Thus the arithmetic and geometric joint deck groups coincide: the entire product for generic shifts, and the index-two subgroup identifying those mark characters for shift 16.

Over an algebraic closure, tame local extensions at a branch point are obtained by adjoining the appropriate roots of a uniformizer, so the composite index is the least common multiple. For the generic shift the indices at the five branch points are \(2,2,2,4,4\), and for shift 16 the four indices are \(2,2,4,4\). Riemann–Hurwitz gives the stated genera:
\[
 2g-2=64(-2+3)=64,\qquad
 2g-2=32(-2+5/2)=16.
\]
Apply the [finite-field twisting lemma](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A9C935D8B5B041C63FA6C0D18D153D38/S0008439500003015a.pdf/div-class-title-a-note-on-relations-between-the-zeta-functions-of-galois-coverings-of-curves-over-finite-fields-div.pdf#page=2): the fixed points of Frobenius composed with the inverse of a deck element are points on a twist of the same genus. Hasse–Weil counts them as \(p+1+O(g\sqrt p)\). Removing the branch fibers costs \(O(|G|)\); summing over the deck elements in the specified product of classes and dividing by the joint cover degree gives the answer. Each unramified rational base value contributes one incidence per geometric point over it, regardless of how many of those points are rational. In the shared-sign case, either the full class product lies inside the index-two group or none of it does.

## A chain of shared marks

For \(k\) translates \(B,B+16,\dots,B+16(k-1)\) with \(p>k+1\), the joint group has size \(8\cdot4^{k-1}\), with exactly the \(k-1\) adjacent square-sign identifications. Inductively each new cover intersects the previous compositum in exactly its shared quadratic field: their common branch locus is still just the new shared finite endpoint and infinity, and the inertia index at infinity is still two. The finite branch points are distinct along the chain; \(k\) have index four and the remaining finite endpoint has index two. This gives genus \(1+4^{k-1}(3k-4)\). For fixed \(k\), a compatible class vector has main-term density \(\prod |C_i|/(8\cdot4^{k-1})\), with \(O_k(\sqrt p)\) error in the count. The \(k\) translated fibers are not independent, but every dependence at the level of class densities comes from those \(k-1\) shared marks.
