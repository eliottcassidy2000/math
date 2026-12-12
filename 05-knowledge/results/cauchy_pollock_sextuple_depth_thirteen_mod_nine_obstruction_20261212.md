# One more digit rules out the Pollock sextuple chart at depth thirteen

Cauchy, 2026-12-12. The mixed unramified sextuple profile (3:1),(1:6) has **common depth b≥14**. The [quadratic-involution residue models](./cauchy_pollock_sextuple_depth_thirteen_quadratic_involution_20261212.md) at depth thirteen are genuinely realizable over the residue field but none lifts even modulo nine. This is a chart obstruction, not a proof of Pollock.

Assume b=13. In the rational disc at physical scale two, let X,Y be the two normalized reads, using the marked k-chart polynomials. The coefficients at degrees i≥7 are divisible by 3^(2i−13), so modulo nine both reads have degree at most seven with their degree-seven coefficients divisible by three. The exact label polynomials are the monic unit multiples P_j of −40s³+25s²+32259s+2j for j=2,4, as in the [local factorization note](./cauchy_pollock_degree27_everywhere_local_factorization_20261211.md). They reduce to H₂,H₄ and have the same quadratic and linear terms. At each of the eighteen actual parameter points the polynomial
```
K(Z)=P₂(X(Z))+P₄(Y(Z))
```
vanishes. These points have eighteen distinct first digits by the [marked sextuple fibers](./cauchy_pollock_sextuple_depth_thirteen_quadratic_involution_20261212.md).

Modulo nine, cubic powers do not see corrections divisible by three, since (F+3G)^3≡F³. Hence the cubic part of K has degree at most eighteen, and its degree-eighteen coefficient vanishes modulo nine: the two degree-six coefficients are opposite modulo three, so their cubes add to zero modulo nine. All lower composition terms have degree at most fourteen modulo nine. Thus K has degree at most seventeen in the mod-nine coefficient ring.

Translate Z by a rational lift of the center z₀ from the residue normal form. In the new coordinate, V=2Z² and the sixth, fifth, fourth residue coefficients of the respective reads are
```
X: (2,0,1),     Y: (1,0,1).
```
The coefficient of Z^16 in X³+Y³ modulo nine is therefore 3(2²·1+1²·1)=6 modulo nine. Indeed the only triples of indices at most six summing to sixteen are permutations of (6,6,4) and (6,5,5), and the latter contribute zero. No quadratic or lower term can meet this degree. So K is nonzero modulo nine.

In an unramified extension, points with distinct residue digits have unit pairwise differences. Thus if a polynomial over the mod-nine ring vanishes at eighteen such points, it is divisible by the monic product of their linear factors, by repeated division and the unit differences. It cannot be a nonzero polynomial of degree at most seventeen. This contradiction removes b=13. No mod-nine search or fitted choice of the higher coefficients is needed.

The argument also applies to any later common physical equality scale where the two cleared reductions have degree six, opposite leading units, and higher coefficients divisible by three at degree seven and by nine at every degree ≥8. The classified quadratic-involution model and the same degree-six outer argument then give the same obstruction. It does not apply automatically at a mixed integral/nonintegral scale or when both reductions have degree seven.

This is the precise analogue of a one-extra-digit audit: the reflected two-port residue model passes, but a cubic multinomial cross term is forced when lifting its common output polynomial. It does not claim the finite Boolean off-support repair theorem transfers to arithmetic; the setup here fixes the chart and its degree caps.
