# Why precisely the same reflections make the mixed eighth-gate planes

[Lagrange's generic mixed-plane census](https://github.com/eliottcassidy2000/math/commit/a7c244ef25d0a82f52f86df47d27f04309a492da) found ten compatible signed-motion pairs by a 47×47 exact check. This note replaces the check by an orthogonal-motion lemma valid in every dimension ≥3. It also separates the 5,760 generic planes geometrically: **576 pass through the affine origin; the other 5,184 are spanned by parallel chords and miss the origin**. As in the original census, any finite-field exceptions lie over finitely many primes.

## A continuous motion lemma

Let r,t be nonidentity real orthogonal maps of V with dim V≥3. Suppose for every x,y the chords (x,rx) and (y,ty) lie in a common affine plane (equivalently use the wedge identity, so degenerate chords cause no problem). Then either r=t=−I or r=t is a hyperplane reflection. Conversely both kinds always yield coplanar chords in this wedge sense: the two reversal chords meet at 0, and the two reflection chords are parallel.

Write u=(r−I)x and v=(t−I)y. The condition is
```
u ∧ v ∧ (y−x)=0.
```
Replace x by −x and add/subtract to separate the two bidegrees. For any fixed nonzero w∈im(r−I) this implies w∧ty∧y=0 for all y. Let W=w-perp and let pi be projection to W. Thus pi(ty) and pi(y) are always dependent. For y in W this means pi t|W is a scalar aI: apply it to each basis vector and the sum of every two basis vectors. Now set y=z+w, with z arbitrary in W. It follows that pi(tw) is proportional to every nonzero z, so pi(tw)=0 since dim W≥2. Orthogonality then gives t=aI on W and bI on the w-axis, with a,b∈{1,−1}.

If t=−I, the swapped wedge statement gives the same diagonal description of r along **every** line, hence r=−I as well (a linear map that preserves all lines is scalar). Otherwise t has exactly one exceptional eigenline, its w-axis. The w-axis is unique because dim W≥2. Since every nonzero w∈im(r−I) must give this same axis, r−I has rank one: r is the hyperplane reflection in that normal. Now interchange r,t to conclude rank(t−I)=1 as well, and the normals agree. No signed-permutation census is needed.

## Apply it to the two independent signed orbits

In the affine chart s=1, write A and B for the separate 48-point eighth-read orbits. Their splitting fields are independent as in the [two-gate Galois calculation](https://github.com/eliottcassidy2000/math/commit/b088007aaf44b0e84bad705a5945c28698c97e89). Thus if a plane for one pair x,rx and y,ty exists in characteristic zero, independent conjugation gives the wedge identity for all choices of x in A and y in B with r,t fixed. Sign reversal separates its (1,2) and (2,1) parts.

A free signed orbit spans the affine coordinate space and determines all homogeneous quadratics: sign changes isolate the off-diagonal entries, and permutations of the three distinct squared coordinates span the diagonal coordinates because their sum is nonzero. (Differences of exchanges span the two-dimensional zero-sum subspace.) The same argument is given in the census. Each separated wedge identity now holds on all vectors by polynomial interpolation on the two orbits, and hence the real lemma applies to the rational motion matrices. The only allowable motions are the three coordinate sign flips, the six signed exchanges, and full sign reversal.

Each motion forms 24 unordered chords in each orbit, hence 24² planes. The no-(3,1) and no-(1,3) argument of the census ensures distinct marked chords give distinct mixed planes. For reversal the resulting 576 planes are central. For a reflection with normal w, the quotient along w sends the two chords to pi(x) and pi(y), so the spanned plane is central iff the two images lie on the same line through zero. Here pi(x) is nonzero: the nine normals have a zero coordinate, whereas no point of the orbit does. If the collinearity held in characteristic zero, independent conjugation of y would put the entire projection of B on that same line, contradicting its linear span. Thus the nine reflections give 9·576 noncentral planes and each carries parallel marked chords.

The new central/noncentral split also persists outside a finite set of common primes: reduce the same finite list of nonzero determinants and add their norm primes to the existing exceptional set. It does not assert that all exceptional sections are noncentral, or that these geometry types determine the full deck Smith profile.
