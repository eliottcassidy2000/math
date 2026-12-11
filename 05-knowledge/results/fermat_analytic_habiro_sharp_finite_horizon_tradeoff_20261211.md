# The analytic Habiro finite-horizon tradeoff is exactly a base-p digit inequality

**Proved.** Among rank-one valued-field approximants in characteristic p, the finite-horizon forward convergence score and the uniform inverse defect have an exact optimal linear tradeoff. The optimal balanced error goes to zero as 1/√((1−1/p)log_p N), and can be approached in ordinary finite extensions. They necessarily vary with the horizon. No single ordinary nonzero nonarchimedean Banach algebra, or Hausdorff topology defined by submultiplicative nonarchimedean seminorms, carries the full displayed convergence conditions with contracting u.

This follows the [valued-field obstruction](fermat_analytic_habiro_valued_field_nullsequence_obstruction_20261211.md) for the presentation in [Scholze's Lecture XIII](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The finite schedule below is a numerical frontier, not a construction of a point of the analytic ring, an analytic cover, or a proof about its Tate line.

## Exact finite carry inequality

Let v be real-valued, v(u)>0, q a unit with finite order r in the residue field, q not a root of unity in the field. Put s=v(1−q^r); P_N=∏_{i≤N}(1−q^i). Compare
```
forward score F_N = v(P_N)/(N v(u)),
inverse defect I = sup_{m≥1} v(1−q^m)/(m v(u)).
```
These are meaningful in the only sector that can have positive forward score. The exact Frobenius factorization of the preceding note gives I=s/[r v(u)] and
```
F_N/I = (r/N) Σ_{j≤N/r} p^ord_p(j)
      ≤ (1/N) Σ_{j≤N} p^ord_p(j) = L_p(N).
```
The inequality is termwise in the weighted floor presentation:
```
N L_p(N) = N + (p−1) Σ_{a≥1} p^(a−1) floor(N/p^a).
```
For the r expression replace every floor(N/p^a), including a=0, by r floor(N/(r p^a)). The latter never exceeds the former. Equality holds precisely when r divides each floor(N/p^a), equivalently when r divides **every base-p digit of N**. Thus the residue-one approach is always optimal; at horizons N=p^h no other residue order ties. The usual estimate L_p(N)=(1−1/p) log_p N+O(1) follows by replacing each floor by its argument and bounding the total discarded error as a geometric sum. For N=p^h one has L_p(N)=1+(1−1/p)h exactly.

## An optimal diagonal schedule, not a field point

For any I>0 the optimal ratio is the line F_N=L_p(N) I. It is attained for positive rational I=s/e by using u=t^e, q=1+t^s in F_p((t)), and rational ratios are dense. As a single scalar figure of merit take max(I,1/F_N) for F_N>0. The exact infimum over finite extensions of F_p((u)) is L_p(N)^(-1/2): one must have 1/F_N≥1/(L_p(N)I), and the two terms meet at I=1/√L_p(N). In the restricted family q=1+t with integral e, choosing e nearest to √L_p(N) approaches the same leading constant. More generally in this family, simultaneous F_N→∞ and I→0 are equivalent to
```
e(N) → ∞ and e(N)/log_p N → 0.
```
This uses a growing ramification degree, not a single point satisfying stronger and stronger tests. Indeed the models with q=1+t obey the marked algebraic relation u=(q−1)^e. There is no unital field homomorphism between two such models of different e preserving both marked parameters: that would force a nonzero power of their uniformizer to equal 1.

The digit comparison is an exact carry principle: residue order r replaces each forward floor by its largest r-multiple below it, while the worst inverse rate uses a single power-of-p ladder. Forecasting convergence from either rate alone can miss the obstruction.

## Why a usual Banach completion cannot repair this

A nonzero commutative unital nonarchimedean Banach ring has a bounded multiplicative seminorm by [Berkovich, *Spectral Theory and Analytic Geometry over Non-Archimedean Fields*, Theorem 1.2.1](https://doi.org/10.1090/surv/033). Its seminorm kernel is prime, and completing the fraction field of the quotient yields an ordinary real-valued nonarchimedean field. If the Banach ring had units u,q and 1−q^i for all i, with u^m→0 and both Habiro families tending to zero, those statements would pass to this field under the bounded map. Invertibility ensures that none of these units maps to zero. That contradicts the rank-one calculation in the preceding note, regardless of the resulting residue characteristic.

The same argument applies to any nonzero Hausdorff topology defined by a separating family of submultiplicative ultrametric seminorms: choose a nonzero seminorm, quotient by its null ideal, complete, and apply the Banach argument. In particular, simply assembling a standard projective family of compatible ordinary Banach norms cannot produce a nonzero target satisfying these two convergence families. This does not rule out a more general analytic or bornological construction, or infer the structure of the actual solid analytic ring from the two displayed requirements alone.
