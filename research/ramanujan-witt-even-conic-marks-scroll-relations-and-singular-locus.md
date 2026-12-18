# Every even-mark equal-tag conic algebra is one scroll pullback

For a split smooth plane conic Q=0 over a field of odd characteristic, mark 2h distinct rational points, h≥1. Let B be the equal-tag algebra: a plane form tagged n must have tangent-weight order at least n at each point. The [even-mark generator theorem](https://github.com/eliottcassidy2000/math/blob/853c071a84a79a6420f98a7f161a11ee8f7507fd/research/marked-conic-equal-tag-generators-arbitrary-number-of-views.md) gives six generators. In fact the [two-mark scroll presentation](https://github.com/eliottcassidy2000/math/blob/e7739b03c613636ea3b5cb9023ebb108c225c741/research/ramanujan-witt-two-mark-equal-tag-scroll-six-generators.md) gives **all relations for every even number of marks**. The relation pattern is unchanged, but the geometric singular locus records the marked lines.

Let A=K[X,Y,Z]. Pair the 2h points arbitrarily and let F be the product of the h chords through the pairs. Its restriction to the conic has exactly the chosen simple zeros. Put W=FT, U=QT, V=QT². Then
```
B = A[W,U,V] / ( QW−FU, UW−FV, U²−QV ),
```
where the left notation on the right means freely adjoin symbols before imposing the relations. Their bidegrees are (h,1),(2,1),(2,2) on W,U,V. This is the 2-by-2 minor ideal of the array with rows (Q,U,F) and (U,V,W). In particular, four marks have the same relation types as two, but the chord product F now has degree two.

## Why there are no hidden relations in the pullback

In the polynomial base K[S,L], the algebra with W=LT, U=ST, V=ST² has precisely the scroll minors. Reduce U² to SV, LU to SW, and LV to UW. Normal words have either unused L and no U,V, or no unused L and at most one U. The fixed base exponents of S,L and total tag select a unique normal word, so none are linearly dependent.

Substitute S=Q and L=F. The two forms are a homogeneous regular sequence in A, since Q is irreducible and does not divide F. For an elementary flatness proof, choose homogeneous lifts of a K-basis of A/(Q,F). These span A freely over K[S,L]: span follows by induction on homogeneous degree, reducing modulo (Q,F); independence follows from the graded Hilbert series, since the regular sequence gives H_(A/(Q,F))=(1−z²)(1−z^h)H_A. Hence the base change preserves the injection of the scroll algebra into K[S,L,T], now giving an injection into A[T]. Generation of B itself can also be seen by restriction: at tag n its boundary is F^n restricted to the conic times the unmarked binary forms of degree 2m−2hn, all of which lift. The kernel of restriction divides by Q and lowers n by up to two. This proves both the presentation and completeness.

The Hilbert series is explicitly
```
H(z,t) = (1−z²)(1−z^h)/((1−z)^3(1−t)) *
 [1/((1−z²)(1−z^h)) − t/((1−z²t²)(1−z^h t))].
```
This follows either by base change or by counting tag 0 through b+2a on a scroll base monomial S^a L^b. The rational expression is to be expanded after the removable cancellation at t=1.

## Singular locus of the geometric affine model, as a set

The dimension is four. Where Q or F is nonzero the relations eliminate two of W,U,V, so the model is smooth. Where Q=F=0 they imply U=0. At a nonzero base point of Q=F=0, dQ and dF are linearly independent: the smooth projective conic and the chosen divisor meet transversely at each simple root. Evaluating the three differentials leaves
```
W dQ,     W dU − V dF,     −V dQ
```
(up to harmless signs). The Jacobian rank is two unless W=V=0. Over the base origin dQ=0; the Jacobian there has rank at most one, so its whole (W,V)-plane is singular. Thus the singular set is the union of (i) the plane over the origin and (ii) the zero-section on the 2h marked cone lines. They meet at the origin of the fourfold. This describes the geometric set, not a scheme structure on its singular locus.

The [independent-mark generator formula](https://github.com/eliottcassidy2000/abstract-structures/blob/3df28c0501b00c84b23befa1b3a022b54819342c/abstract-concepts/marked-conic-arbitrary-points-generator-count-and-three-demand-obstruction.md) illustrates a different projection: that algebra has many more generators. The fact that every even equal-tag algebra shares one scroll does not erase the individual mark locations in the plane, and it does not add more sectors to the original Witt source tests.
