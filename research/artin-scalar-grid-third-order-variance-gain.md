# The third adaptive-bin term detects variation that the endpoints miss

The [second-order note](https://github.com/eliottcassidy2000/math/blob/a524b07a6098df998c29d1e48fb4d1b4807c4ef3/research/hardy-artin-adaptive-bin-sharp-second-order-cost.md) shows that equal square-root mass is optimal through order R^-2. At order R^-3 the best grid is generally different.

Let f>0 be C^3 and nonincreasing on a fixed interval [0,X], X>0. Put s=∫_0^x sqrt(f), L=s(X), a=L/R, and b=(d/ds)log(dx/ds)=-f'/(2 f^(3/2)). Write bar b=(∫b)/L; all integrals below are in s from 0 to L. For the scalar objective sum f(x_i)(x_(i+1)-x_i)^2, the minimum is

    R a² + a² ∫ b + a³ [ ∫(7b²/12 − b'/6) − ∫(b−bar b)² ] + O(a⁴).

The equal-s grid has the same formula without the subtracted variance. Equidistribute the density 1+a(b−bar b) in s to attain the displayed minimum to this precision. This density is positive for sufficiently large R and has total L.

## Proof

Write k_i=s_(i+1)−s_i and delta_i=k_i−a. If v=dx/ds, inverse-coordinate Taylor expansion gives a cell cost k²+b k³+c k⁴+O(k⁵), where c=v''/(3v)+(v'/v)²/4=b'/3+7b²/12. Integrating b over that cell instead of sampling at its left endpoint gives the equivalent expression k²+k² ∫_cell b+(c−b'/2)k⁴+O(k⁵).

It suffices to consider grids no more expensive than equal mass. By the second-order proof's coercive lower bound, D=sum delta_i²=O(a³) and all k_i=O(a). Hence sum |delta_i|=O(a). In the integrated cubic term, expand k²=a²+2a delta+delta² and use ∫_cell b = a b(s_i)+O(|delta_i|+a²). The total error after keeping a²∫b and 2a² sum b(s_i)delta_i is O(a⁴), by a D=O(a⁴) and a³ sum |delta_i|=O(a⁴). Similarly sum (c−b'/2)(s_i) k_i⁴=a³ ∫(c−b'/2)+O(a⁴): replace k_i⁴ by a³k_i at a cost O(a³ sum |delta_i|), then use a left Riemann sum. Also sum k_i⁵=O(a⁴).

Since sum delta_i=0, complete the square:

    D+2a² sum b(s_i)delta_i =
      sum [delta_i+a²(b(s_i)−bar b)]² − a⁴ sum (b(s_i)−bar b)².

For the last sum, a times the left sample sum differs from the integral by O(a), using sum |delta_i|=O(a) as well as the Riemann error. Dropping the square gives the lower bound; the proposed density gives delta_i=−a²(b(s_i)−bar b)+O(a³) uniformly, so that the square sum is O(a⁵). It also has D=O(a³), so all expansions apply. This proves the claim.

## Two checks

For f(x)=(1+x)^(-2), the exact cost is sum (exp(k_i)−1)² and strict convexity makes equal mass exactly optimal at every R. Here b=1 and the coefficient is 7L/12, as the exact expansion also gives. For f(x)=exp(−2x), s=1−exp(−x) and b=1/(1−s); at X>0 the variance is strictly positive, so equal mass genuinely loses at third order. The endpoint logarithm captures the mean b, not its variation.

This applies to the positive smooth scalar Artin envelope in the [mesh-factor audit](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). It does not alter the source's same-integer-part condition or common normalization, and proves no new arithmetic correlation, prime estimate, or shtuka reconstruction.
