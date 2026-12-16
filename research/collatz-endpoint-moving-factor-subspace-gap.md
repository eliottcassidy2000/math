# Moving endpoint-repeat factors cannot approach the square-root radius too closely

The [fixed-cover obstruction](https://github.com/eliottcassidy2000/math/blob/4ea4ca678900df29fa4d8ab8f218633f78ae48a1/research/collatz-endpoint-pell-siegel-closes-ramified-covers.md) does not by itself constrain factors that vary with the Pell parameter without any fixed algebraic relation. The Subspace Theorem does give a quantitative **exponent barrier** for those moving factors.

Fix any positive nonsquare endpoint twist (X^2-DU^2=E=803149), with rational U and positive integer X on the minus rail. For any fixed epsilon in (0,1/2), all sufficiently large X have the following property: every positive integer factorization (a b=P) of an admissible noncentral repeat product at phase 7544 or 7708 satisfies
```
|a−b| > X^(1/2−epsilon).
```
The threshold is allowed to depend on the fixed twist and epsilon. It can be chosen uniformly over the finitely many offsets in the two strips. In particular the larger factor exceeds the product's square root by more than half this amount. This is not a fixed-factor or fixed-cover assumption.

## Proof

The strip analysis gives (4P=A^2(X^2-B)) with (A=\sqrt{l/2124}>0), (l=y/4), and (0<B<E) nonsquare (all [mandatory noncentral offsets](https://github.com/eliottcassidy2000/math/blob/6a1653f23d6b5df01d6da1f1d455deac067bed99/research/collatz-endpoint-pell-all-multiplication-cover-obstruction.md) have these properties). Absorb the rational square factor of D into U. We may suppose D is a squarefree positive integer and U≥0. Rational U is then integral: in reduced form its squared denominator divides squarefree D.

Put S=a+b and G=|a−b|. If G≤X^(1/2−epsilon), then
```
S²−A²X² = G²−A² B,       |S−AX| = O(X^(−2 epsilon)).
```
The second assertion uses S+AX≥AX and epsilon<1/2. Similarly the endpoint equation gives (0<X-\sqrt D,U=E/(X+\sqrt D,U)=O(X^{-1})).

Apply the [classical Subspace Theorem](https://annals.math.princeton.edu/1972/96-3/p06) to the three independent algebraic real linear forms in the integer vector (S,X,U):
```
S−AX,      X−sqrt(D)U,      X.
```
Their product in absolute value is O(X^(−2 epsilon)), and the vector height is asymptotic in order to X. Beyond a finite range the Subspace Theorem with exponent epsilon puts all such triples in finitely many proper rational subspaces. If there were infinitely many triples, one such subspace would give a rational linear relation along infinitely many of them. Its coefficient of S cannot vanish, because (U/X\to 1/\sqrt D) is irrational. Write it S=αX+βU with rational α,β. Taking limits gives A=α+β/√D.

If A is rational, β=0, S=AX, and (G^2=A^2 B), impossible for rational G since B is nonsquare. If A is irrational and lies in Q(√D), it is a pure quadratic radical, so α=0 and β=A√D. Then (S^2=A^2 D U^2), giving (G^2=A^2(B-E)<0). If A is outside that quadratic field the limiting relation itself is impossible. Every rational subspace is thereby eliminated. Finally, if b is the larger factor, (b-a=(b-\sqrt P)(1+\sqrt P/b)\le 2(b-\sqrt P)).

## Meaning for the aperture

For phase 7708 the leading square-root radius is (v\sqrt{2124\cdot1927}); the exact product root differs from this by O(1). A noncentral 7708 repeat on an unbounded sequence in a fixed twist therefore cannot have radius (v\sqrt{2124\cdot1927}+O(v^{1/2-\epsilon})) for any positive fixed epsilon (apply the theorem with a slightly smaller epsilon to absorb the constant). The phase-7544 bound is relative to its own lower product floor. The result leaves general radius (C v) with fixed excess C over the floor open, as well as changing twists. Nothing here bounds Collatz descent.
