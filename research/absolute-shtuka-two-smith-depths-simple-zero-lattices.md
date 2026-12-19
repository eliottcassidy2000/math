# Two Smith depths: exact line, reciprocal displacement, and simple local zeros

In the [subcritical Smith polynomial](./absolute-shtuka-subcritical-orbit-zeros-smith-polynomial.md), suppose the finite Smith depths take two distinct values, the lower with multiplicity r, the upper with multiplicity s, and their difference D>0. There are exactly D distinct simple limiting logarithmic zero lattices. Their real parts are all exactly r when r=s, strictly below r when r<s, and strictly between r and r+s when r>s. Swapping r and s reflects the real parts about (r+s)/2 and preserves the absolute angular phases. This is a theorem about local finite-period normalizers in the limit, not a global zeta or L-function assertion.

## Normalize to a two-parameter polynomial

Set t=p^(γ−r−s), y=p^s t, a=p^(−s), b=p^(−r), and h=(1−a)/(1−b). Dividing the Smith polynomial by its first monomial and first coefficient leaves
```
Q(y)=1+(1−a)(y+...+y^(D−1))+h y^D,
(1−y)Q(y)=1−ay−h y^D(y−b).
```
Indeed the shell value at the lower depth is A; the next D−1 shell values are A p^(sj), and the last is A p^(sD)(1−p^(−r−s))/(1−p^(−r)). Taking first differences and rescaling gives Q. The actual lower depth only contributes the removed monomial and scalar.

On |y|=1 an alleged root other than 1 would force equality of |1−ay|²/(1−a)² and |y−b|²/(1−b)². Each is 1+2u(1−cos θ)/(1−u)² with u=a or b, strictly increasing in u when y≠1. At y=1 the coefficients give positivity. For a<b the unit-circle root count is constant on that connected region, and the limit a→0,b→1 gives Q/h→y^D, putting every root inside. For a>b, a→1,b→0 gives Q→1 and every root is outside. Apply Rouché in both limits. The earlier subcritical theorem gives |t|<1 throughout, which is the upper bound r+s. The exact identity Q_(b,a)(y)=y^D Q_(a,b)(1/y)/h gives reciprocal reflection.

## Simplicity even off the line

At a root y of Q none of 0,b,1,1/a is possible by positivity. The local equation is F(y)=h^(−1) for F(y)=y^D(y−b)/(1−ay); if Q had a multiple root, then F' would vanish there. After removing nonzero factors the derivative numerator is
```
N(y)=D(y−b)(1−ay)+(1−ab)y.
```
This quadratic is negative at zero, positive at b and 1/a, and negative at sufficiently large positive y. Thus both its roots are real positive, one in (0,b), one beyond 1/a. They cannot be roots of Q, which has positive coefficients. This proves simplicity irrespective of balance.

## Phases on the exact line

When a=b, h=1 and F is a finite Blaschke product. On y=e^(iθ) its argument rises at rate D+(1−a²)/|e^(iθ)−a|². Hence F(y)=1 has D+1 points on the circle, with y=1 removed by the factor 1−y. Before removing 1 the consecutive phase gaps are bounded by 2π/[D+(1+a)/(1−a)] and 2π/[D+(1−a)/(1+a)]. The two adjacent gaps merge when 1 is removed. Thus every distinct-depth, rank-two model has D simple local lattices on Re γ=1.

For fixed a,b as D increases, Rouché on |y|=1±ε puts the roots in a fixed thin annulus: the first or last term of 1−ay−h y^D(y−b) dominates respectively when ε is sufficiently small and D large. The removed point 1 is in the annulus. Taking absolute values at a root gives |log |y||=O(1/D), uniformly. Substitution back into the logarithms of the two factors gives
```
D log|y| = log( |1−a e^(iθ)| / (h |e^(iθ)−b|) ) + O(1/D),
θ=arg y.
```
This concerns a family of Smith height separations. It is distinct from the precision limit at fixed depths.

This local calculation extends the [endpoint zero equation](./absolute-shtuka-critical-window-complex-zero-lattice.md) and the [phase-independent finite Smith bound](./absolute-shtuka-subcritical-orbit-zeros-smith-polynomial.md). The two-depth normalization and phase balance came from a parallel research pass; the derivative exclusion shows that even displaced roots have no repeated local lattice.
