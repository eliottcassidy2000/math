# An explicit rational twist realizes the free signed six-clock

The [ordered-root curve](https://github.com/eliottcassidy2000/math/blob/cb35bcbc24184c56c1bf83d85ec5510d022a3b16/research/erdos-riesel-dihedral-prym-rational-model-paley-blindness.md) is the curve of all ordered roots of t³−3t−2(x³+x), with the projection to x. Its [central holomorphic negation](https://github.com/eliottcassidy2000/math/blob/e0c2fe1bcbf6a6c7d75a2773ea57451c1e87ee23/research/nemenyi-riesel-rational-model-four-elliptic-factors.md) is not free. But composing that negation with conjugation, not using it alone, gives a **free antiholomorphic involution**.

Explicitly, take the smooth projective ordered-root curve X′ over Q of
```
u³ + 3u − 2(v³ − v) = 0.
```
Over Q(i) set x=iv and t=iu; the substitution carries the new equation to the old one and identifies the two ordered-root curves. Rational conjugation on X′ corresponds on X to conjugation followed by simultaneous negation of base and roots. It commutes with every label permutation.

For finite real v, the derivative in u is 3(u²+1)>0 for real u, so the fiber always has exactly one real root and two nonreal conjugate roots; the discriminant is strictly negative. The same holds above infinity, using u/v, whose limiting cubic is z³−2 with three distinct roots. Therefore the ordered-root curve X′ has **no real points**, whereas the one-root elliptic quotient E′ has exactly one real point over each point of the real projective v-line, and is unramified there. Its real oval maps homeomorphically to that circle, as required by [Fermat’s signed-clock test](https://github.com/eliottcassidy2000/math/blob/c22f50b3375c6661a0c57cb49b93f7ec59fd458c/research/fermat-riesel-signed-clock-real-elliptic-oval.md).

The root rotation σ of order three remains free over C by the original model. If h is ordinary conjugation on X′, then σ and h commute, and any odd element σ^j h has cube h, so it is free too. Thus σh generates an actual free cyclic order-six action with the required orientation signs on this genus-four curve. The topological quotient is nonorientable with Euler characteristic −6/6=−1, hence has nonorientable genus three. The hyperelliptic discriminant quotient is the real-empty genus-two curve w²=−3(1+(v³−v)²).

## What happens to the elliptic factors

Nemenyi’s rational factorization persists with two of the three classes twisted by −1:
```
J(X′) ∼_Q (E^(−1))² × E_+^(−1) × E_−.
```
Here E is the old one-root elliptic curve, and the other two are Nemenyi’s factors. The central negation acts by −1 on E and on E_+ (fixes x², negates discriminant w); it acts trivially on E_− (both x² and xw are unchanged). The twist cocycle therefore has precisely the indicated signs. The reflection pullbacks remain Q-defined, so the elliptic square and its A₂ polarization still descend on the new model.

This realizes the free signed cover type in rational equations. It does not identify the full marked graph action with this particular algebraic model, imply rational rank, or give a Riesel covering result.
