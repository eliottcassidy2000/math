# The nonsplit Gilbreath clean sets form a projective design with elliptic fourth incidences

The [one-defect norm-torus model](https://github.com/eliottcassidy2000/each-problem/commit/4c240f92732a66b4be6eb1597fcac00abcad22eb) identifies nonsplit complete clean blocks with translates and dilates of C_a={u: chi(u²−a)=−1} for nonsquare a. On adjoining the point at infinity and both sides of every such trace cut, there is an exact dictionary with projective geometry, the Paley graph over the quadratic extension, and the [Legendre elliptic family](https://web.math.princeton.edu/~nmk/newratio33.pdf).

For odd q, this gives a simple 3-design with q+1 points, q(q−1) blocks, block size (q+1)/2, and triple incidence (q−1)(q−3)/8. For a four-set with cross-ratio t, its block incidence is exactly

    ((q−3)²−a_q(E_t)²)/16,    E_t: y²=x(x−1)(x−t).

Thus equal lower incidences conceal an actual elliptic trace, up to sign, at order four. The construction is **not** a 4-design for any q>=7. It says nothing yet about the longest arithmetic progression inside one side.

## From a conjugate pair to a projective cut

Write each off-base conjugate pair as z=b±sqrt(a) with b in F_q and a nonsquare. At a finite point u give it the sign

    s_z(u)=chi(Norm(u−z))=chi((u−b)²−a).

Set s_z(infinity)=+1. The two sides each have (q+1)/2 points: the finite sign sum is −1, by counting factorizations of u²−v²=a. The negative side is the clean set. In the Paley graph on F_(q²), the F_q points form a clique, and this negative side is precisely the set of its vertices nonadjacent to either member of the conjugate pair, since the extension quadratic character is chi composed with the norm.

A projective linear transformation over F_q permutes conjugate pairs and sends their sign pattern to the transported pattern times one constant sign. To see it without an infinity exception, represent a rational point and z by homogeneous columns. Under the same matrix, their determinant is multiplied by its determinant, whose norm is a square; rescaling the rational representative has square norm too. Rescaling the chosen representative of z contributes a constant at every point. This proves invariance of the unordered cuts, and of the family of their two block sides. The projective group is sharply 3-transitive, so simple counting gives triple incidence and the lower design parameters.

**No duplicated sides.** If two different conjugate pairs had the same cuts, since both ordinary signs are positive at infinity their positive sides would agree. On every finite u the product of their two distinct monic irreducible quadratics would be square and nonzero. The smooth curve with that quartic as y² would have 2q affine points and two rational points at infinity, contradicting Hasse's bound for a genus-one curve. Thus every labeled pair yields a distinct cut.

## Why the fourth incidence is a squared Frobenius trace

Use projective transitivity to move the four points to (infinity,0,1,t). For an off-base z, write c_x=chi_(q²)(z−x) for x=0,1,t. The only possible block containing infinity is the positive side. It contains all four iff the three signs are all positive. Equivalently, with the infinity sign included, all four signs agree. The indicator expands as one eighth of one plus the six pair products plus c_0 c_1 c_t.

Sum over all z in F_(q²) minus F_q, and divide by two to identify conjugates. Each of the six pair sums over z is −(q−1): projective transport of a pair product removes the common sign and reduces to the pair (infinity,0), where the extension-field sum is zero and each of the q−1 nonzero base arguments contributes +1. The triple product sums to −a_(q²)(E_t)−(q−3); this is the extension-field cubic character sum with its q−3 nonzero base values removed. Using a_(q²)=a_q²−2q, the numerator is

    q(q−1) − 6(q−1) + q+3−a_q² = (q−3)²−a_q².

This explains why quadratic twisting does not change the incidence. The putative constant fourth incidence would be (q−1)(q−3)(q−5)/(16(q−2)); its numerator is 3 modulo q−2, so it cannot be an integer at q>=7.

There is a second elliptic curvature comparison: for distinct pairs z,w, let a be the trace of the smooth quartic curve y²=Norm(x−z)Norm(x−w). The full projective sign correlation is −a, including the infinite point. Thus equal-normalized sides have intersection (q+1−a)/4, and their sign words have Hamming distance (q+1+a)/2; reversing one side exchanges a with −a in these formulas.

A direct replay enumerated all b and all nonsquare a and confirmed the fourth formula for all 298 pairs (q,t) with q prime from 3 through 47. At q=23 the fourth incidences are 21,24,25, with identical incidences on every three points. The same family of elliptic curves appears in the atlas's [Witt carry / Legendre marker](https://github.com/eliottcassidy2000/abstract-structures/blob/a417c2478be73bfad7995cd8e2e74d13bcbe8713/abstract-concepts/length-two-witt-carry-pade-legendre-marker.md). Here one sees a trace through marked fourth incidences, not the Padé donor factor, and no identity between those two observers or geometric shtuka is asserted.
