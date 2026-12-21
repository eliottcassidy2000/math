# A rational family realizes a continuum of signed-cover elliptic factors

The [one-real-sheet ordered-root example](https://github.com/eliottcassidy2000/math/blob/8a73959e3ce3c43bb85f35072146038e6362944c/research/cauchy-riesel-free-signed-ordered-root-model.md) belongs to a simple family. For a>0 and b≠0 use the homogeneous cubic pencil
```
t³ + a(x²+z²)t + b x³ = 0.
```
It gives a genus-four ordered-root curve with a free signed C6 action. Its one-root elliptic factor has
```
j = −256 a⁶ / [ b² (4a³+27b²) ].
```
Thus real parameters cover every strictly negative j, and rational parameters yield infinitely many distinct rational j-values while preserving the same free action type. This does not identify the marked Riesel graph on any member.

In the chart z=1 put v=x/t and y=a/t. The quotient with one named root is birational to
```
y² = −a(1+a v²+b v³).
```
The cubic on the right has nonzero discriminant for a>0, b≠0: in monic Weierstrass form use X=−ab v, Y=−ab y, to get Y²=X³−a²X²−a³b². Its discriminant is −16a⁶b²(4a³+27b²), with c4=16a⁴. This gives the stated j, and the elliptic curve implies irreducibility of the one-root cover (the omitted t=0 locus is finite, not a component).

The root discriminant of the pencil is −4a³(x²+z²)³−27b²x⁶. The point x=0 is not a zero. Using z/x, its six zeros are distinct: the three values of (1+(z/x)²) solving a strictly negative nonzero cube equation are distinct, and none is 1. The discriminant is therefore nonsquare and the ordered-root cover has group S3, with six inertia-two branch values. Riemann–Hurwitz gives genus four, and the deck 3-cycle has no fixed points because inertia is of order two. For every real projective base point the coefficient of t is positive in a real homogeneous chart, so the cubic is strictly increasing with one real root; this includes z=0. The ordered-root curve has no real point, so conjugation is free. It commutes with deck rotation; the nontrivial powers of their order-six product are free because the pure rotation powers and conjugation are free and the square of any mixed power with nontrivial rotation is a nontrivial rotation.

The rational-parameter claim follows simply by taking a fixed positive rational a and varying positive rational b. Writing u=b²/a³ gives j=−256/[u(4+27u)], strictly increasing from −∞ to 0. Thus the real-sided cover type cannot determine even the complex isomorphism class of its repeated elliptic factor. The integral A2 polarization and the arithmetic Frobenius mark are separate observables.
