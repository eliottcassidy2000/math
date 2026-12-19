# The reciprocal clock has an exact quadratic width allocation

The [closed-form feedback clock](./absolute-shtuka-ordered-bin-tail-closed-form-reciprocal-clock.md) sends r=1/√α to r+1 at each limiting step. The widths themselves have a telescoping law:
```
b_j = A(r+1)/[r(r+j)(r+j+1)]     (j≥1),
Σ_(j≥1) b_j = A/r.
```
In particular **the fraction of all future width that remains after j steps is (r+1)/(r+j+1)**. This is distinct from the cubic deficit discount, which depends on the total width already accumulated.

Indeed, after j switches the clock total is A_j=A(r+1)(r+j)/[r(r+j+1)]. Taking successive differences gives the displayed b_j. Its reciprocal product is exactly 1/(r+j)−1/(r+j+1), so the unresolved width after j switches is A(r+1)/[r(r+j+1)]. Under this width measure the scaled distance to the thin endpoint has a Pareto tail, not an exponential tail.

There is an exact consequence for finite prefixes of the clock. Stop after j switches, and replace the remaining optimization by the ideal thin payoff 1/3 at the same state. The excess of this policy over F(α) is exactly
```
(A/A_j)^3 [1/3−F((r+j)^(-2))]
 = [r/(r+1)]³ · [3(r+j)+1]/[3(r+j)^3].
```
The final equality uses 1/3−F(x^(-2))=(3x+1)/[3(x+1)^3]. The rate is order j⁻²; for example a desired accuracy ε needs O(ε^(-1/2)) clock steps at fixed r. This identity concerns truncating the limiting clock, not the cost of stopping the finite rational-bin problem, whose terminal penalty is different.
