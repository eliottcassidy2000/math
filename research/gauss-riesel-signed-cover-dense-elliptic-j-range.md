# Signed free six-clocks have one-sheet rational models dense across j <= 1728

The [one-real-sheet restriction](./fermat-riesel-signed-clock-real-elliptic-oval.md) gives j<=1728. That is the sharp complete range over real parameters, not just an inequality witnessed by isolated models. Rational examples are dense across this entire range. Extend the [quadratic-twist fixture](./gauss-riesel-one-real-sheet-quadratic-twist.md) to the pencil
```
t³+3 t = 2(d x³+a x),          a,d real, d != 0.
```
Write v=4 a³/(27d). Exclude v=1. Every real finite fiber has one real simple root since the t derivative is positive; at infinity the fiber is t³=2d and also gives one real simple root. The discriminant is -108[1+(d x³+a x)²]. Its six complex branch points are simple: a repeated one would require 3d x²+a=0 and d x³+a x=±i; eliminating x gives exactly v=1. Infinity is unramified.

The one-root plane cubic is smooth. Affine singularities would require t=±i and the same branch collision, and smoothness at infinity follows from d≠0. Smoothness of a plane cubic implies geometric irreducibility (any two components would meet). Thus the degree-three map has transitive geometric monodromy, containing a transposition from simple ramification, so the ordered-root cover is connected and has monodromy S3. A3 acts freely because the only inertia is of order two. The discriminant quotient has no real points, giving the same free signed order-six action described in the earlier twist. These statements do not identify a chosen graph embedding.

## Exact range

Replace W=T−2a X/3 and use W=1. Then the elliptic reflection quotient satisfies
```
81 Z²=(54d−8a³) X³−36a² X²−54a X−27.
```
The cubic coefficients satisfy B²−3AC=8748 a d and Disc=−57395628 d²; therefore
```
j = -6912 v/(1-v)².
```
For real v<0 this takes all values in (0,1728], with equality at v=−1. The interval 0<=v<1 supplies all nonpositive values. Hence the necessary condition j<=1728 is sharp and sufficient for this family over R. For rational a,d the nonzero parameter v can be prescribed as any nonzero rational, for example take a=1 and d=4/(27v); v=0 is obtained at a=0. These give rational models dense in the real range. In particular the equality case is rational, e.g. (a,d)=(-3,4). Neither the real action nor the complex A2 pairing singles out a j-invariant. Over Q we claim density in the j-line, not that every rational j in that interval is represented by this pencil.

This isolates what the original graph marking would still have to contribute: it must pick additional conformal data if it is to select one of these complex curves.

## Exact rational and integral image of this pencil

In fact the rational image has a simple membership test:
```
j is reached with rational a,d  iff  1-j/1728 is a rational square.
```
The identity is `1-j/1728=((1+v)/(1-v))²`. Conversely take the nonnegative rational square root q and put v=(q−1)/(q+1); this always avoids v=1. The construction above realizes every such rational v, with v=0 handled separately. In particular the **integral** invariants of this pencil are exactly
```
j=1728-3k²,    k=0,1,2,...
```
Indeed if q=u/w in lowest terms and j is integral, then w² divides 1728, hence w divides 24. Conversely every q=k/24 gives the displayed integral j and is realized. This arithmetic restriction is special to the pencil. It is not a necessary condition for a general rational signed cover (other rational pencils can give other values).
