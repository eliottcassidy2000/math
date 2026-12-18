# Incommensurate grid rounding separates exact recovery from the long-shift law

The [same-shift nonlinear prediction law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ed53d56daed4d401aa10b93cf53005b0799635d7/sources/project-zeros-nonlinear-same-shift-rounding-innovations.md) uses a common period. There is a precise analogue without a common period, but it applies to the *long-shift limiting distribution*. For two incommensurate observed widths, exact signed errors determine the original real input/shift coordinate on any bounded interval. Nevertheless the corresponding weak-limit law can leave the next rounding error completely unpredictable. The limit does not commute with conditioning on an infinitely precise record.

## Rational relations compute the residual law

For real widths δ_1,…,δ_n>0, put α_j=1/δ_j. Use the normalized phases x_j=(α_j U−c_j) mod 1 with fixed marked offsets c_j; this covers centered floor and nearest ramps by changing the marks. The signed centered physical error is δ_j(x_j−1/2). Let U be uniform on [0,T], and take T to infinity. After shifting back the marks, the limiting phase law is Haar measure on the closed subgroup
```
H = {x in (R/Z)^n : k·x=0 mod 1 whenever k is integral and k·α=0}.
```
Indeed each character has average 1 if k·α=0 and otherwise has absolute average at most 2/(2πT|k·α|). Trigonometric polynomials determine the limit and identify it as Haar on H.

Observe a set I of earlier errors and ask for one new error j; restrict the subgroup to the coordinates I∪{j}. Define m to be the least positive integer for which
```
m α_j belongs to the integer span of the α_i, i in I,
```
or set m=∞ if there is no such relation. Haar conditional on the observed coordinates is uniform on a coset of the kernel of the projection to I (Haar decomposes over the quotient). On the new coordinate the kernel consists of the multiples of 1/m, or the full circle for m=∞: set all old coordinates to zero in the displayed character equations, and the possible new coefficients are exactly mZ or {0}. The known marks translate the fiber without changing its size.

For finite m the future error is uniform on a progression of m points with spacing δ_j/m. Subtract its conditional mean; the centered progression is independent of the old record. For infinite m it is a continuous uniform ramp, already independent of the old record. In both cases the optimal residual variance is
```
(δ_j²/12)(1 − 1/m²),
```
using 1/∞=0. When widths are commensurate the observed frequencies span (1/L)Z in common grid units, so m=n/gcd(n,L) and the earlier formula is recovered. For example, frequencies (1,√2,(1+√2)/2) have m=2 after the first two observations, with no common period. The limiting next error still leaves exactly 3/4 of its variance.

## The order of limits can change zero error into full variance

Take α=(1,√2,√3) and observe the first two coordinates. At any fixed finite T, exact observations determine U: a difference with both phases unchanged is in Z and in Z/√2, hence zero. On the other hand the three frequencies are rationally independent. Their Haar limit is the full three-torus, so the third signed error is independent of the first two and its variance is δ_3²/12.

This is also a statement about finite precision. Put fixed dyadic bins on the first two phase circles, and measure best squared-loss prediction. For any fixed bin width, first let T grow. Joint convergence on bin rectangles and of the bounded first two moments gives the Haar prediction cost (phase-coordinate boundaries have zero Haar measure). Explicitly, the sum of squared conditional means is a finite sum of terms of the form (integrated error over a bin)²/(bin mass); a vanishing bin mass contributes zero in the limit by boundedness. Here that limiting cost is the full δ_3²/12 for every bin width. In the reverse order, for each fixed T let the bins shrink: the increasing sigma-algebras generate the exact observation and conditional expectations converge in L², so the cost goes to zero. The subsequent limit in T is still zero.

The [Lean same-object identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06609.lean#L45-L58) justifies comparing marked monotone functions of one law. It does not justify replacing an actual arithmetic finite-precision chart by either limit, finding a shared shift law across primes, or assuming commensurability. The two formulas supply discriminating tests for that proposed chart, not an absolute-shtuka reconstruction.
