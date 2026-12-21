# Every rational j <= 1728 occurs in a rational free signed six-cover

The explicit [depressed-cubic pencil](./gauss-riesel-signed-cover-dense-elliptic-j-range.md) has a rational-square restriction on j. It is a restriction of that pencil only. Allow a different projection of the elliptic cubic and **every rational j<=1728 occurs**, with exactly one real sheet and a free signed order-six action. This is a realization of the abstract cover type, not of a particular labeled Riesel graph or its conformal metric.

## Pick the real form where the cubic rises after its last root

For rational j<1728, j≠0, set k=j/(1728−j), A=3k, B=−2|k| and put
```
E: y²=f(x)=x³+A x+B.
```
Here k>−1 and 4A³+27B²=108k²(k+1)>0. The elliptic discriminant is negative, and the formula for j gives the prescribed value. Use (A,B)=(0,−1) for j=0 and (A,B)=(1,0) for j=1728. In every case the only real root x0 of f has f′(x)>0 for all x≥x0. If A>0 this is immediate; if A=0 and B<0 then x0>0; if A<0 and B<0, the real root is to the right of the positive critical point because the value at that local minimum is negative. This choice of real twist is essential to the simple projection argument.

## Project from sufficiently far to the left

Choose a rational s<x0. The slope map from (s,0),
```
m = y/(x−s),
```
is a degree-three projection since (s,0) is not on E. For real finite m it has exactly one real point above m once s is sufficiently negative: on x≥x0 the function f(x)/(x−s)² is strictly increasing from zero to infinity. Its derivative has the sign of (x−s)f′(x)-2f(x). The continuous function 2f(x)/f′(x)−x tends to minus infinity, so choose s strictly below the negative of its supremum and below x0. Then this derivative is positive everywhere on the half-line. The sign of m chooses the sign of y; m=0 gives (x0,0). Above m=infinity the vertical line x=s has no finite real point and meets E transversely at its unique real point at infinity. Thus the real restriction is unramified and bijects the oval to the real projective line. For m=0 one may check transversality directly from f′(x0)>0.

Avoid centers on flex tangent lines. There are only finitely many forbidden s: a flex tangent line intersects the center line y=0 in at most one point unless it is that line, and y=0 itself meets E in three simple complex roots. All branch fibers are then simple, since a line cannot be tangent to two distinct points of a cubic and a triple contact was excluded. There are six distinct finite or projective branch values, by Riemann–Hurwitz (none is real).

## The signed six-cover

The projection has transitive geometric monodromy since E is a smooth irreducible cubic. Its simple branch transpositions generate monodromy S3. Take the normalization of its ordered-root cover over Q. The genus is four by the six simple branch values. The three-cycle sigma acts freely since inertia has order two. Its quotient is the genus-two discriminant cover. There is no real point on that quotient, because the real fibers have precisely one real sheet and two nonreal conjugates, so complex conjugation there acts by an odd permutation. Thus the antiholomorphic involution h is free on the quotient and upstairs, and every odd power of sigma*h is fixed-point-free as well. Every nontrivial even power is a free deck rotation. This realizes the free signed C6 action over a rational model with the prescribed elliptic invariant. The reflection quotient is the original E.

This removes the residual rational-square condition and explains why the actual marked graph needs more geometric data than the signed action type or the A2 pairing. The converse j<=1728 is [the real-oval restriction](./fermat-riesel-signed-clock-real-elliptic-oval.md).
