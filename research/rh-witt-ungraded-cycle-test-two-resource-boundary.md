# Ungraded path matrices: a two-resource extension and a shortest-cycle counterexample

This sharpens the scope of the [shortest surviving cycle theorem](https://github.com/eliottcassidy2000/math/blob/e0dd77590da5c63ab99aaf39fef027b56a6face9/research/rh-witt-shortest-surviving-cycle-exact-principal-minor-test.md) and the [tap path-matrix formula](https://github.com/eliottcassidy2000/math/blob/d16fb2540adf452840a2b03bbc84234bbbeffc71/research/rh-witt-modular-overlap-path-matrix-and-wrap-budget.md).

## Positive boundary: order three with a single southwest corner

Work in R=(Z/p^k)[T]/(T^(D+1)). Suppose every nonzero off-diagonal entry factors as p^a T^b times a unit of R, with a,b nonnegative. This allows nonmonomial entries, as long as their least-degree nonzero coefficient realizes their least p-adic valuation. For matrices of order at most three, the shortest-cycle test remains exact without a common grading.

In fact assume all two-cycles vanish. If two opposite triangles survived, their union decomposes into the three reciprocal two-cycles. Each pair must hit the p-adic cutoff or the degree cutoff, so two hit the same cutoff. But the entire union has valuation at most 2k−2 and degree at most 2D. This is impossible. Thus a surviving triangle is unique and cannot cancel in the determinant. This two-resource argument also applies on any set where two different surviving Hamiltonian cycles have a decomposition into at least three strictly shorter cycles. No general ungraded assertion is made at higher order.

## Sharp order-three failure for arbitrary ungraded polynomials

Put p=5, k=4. In (Z/625)[t] set
```
a=25+40t+7t²,          b=25−40t+7t².
ab=49t⁴   mod 625,
a³=375t³  mod (625,t⁴),  b³=250t³ mod (625,t⁴).
```
The product identity comes from a=(5+t)(5+7t), b=(5−t)(5−7t) and 7²≡−1 mod 25. For the cube, in degree three the two contributing exponent patterns are (1,1,1) and (0,1,2); the coefficient is 40³+6·25·40·7≡375 mod 625. The other cube is obtained by t↦−t. Lower degrees vanish mod 625.

On three marked taps orient the cyclic arcs using A=T³a(T⁴) and the reverse arcs using B=T³b(T⁴). Truncate through degree 21. Every 2-cycle gives AB=49T²²=0 in the truncation. The two oriented 3-cycles give A³=375T²¹ and B³=250T²¹, both nonzero and opposite modulo 625. Hence all principal minors agree with their diagonal products however the diagonal is chosen, although two shortest off-diagonal cycles survive. Order two cannot give this counterexample, as its determinant has just one off-diagonal product.

These are genuine path-count polynomials, not a signed-edge fiction. Use 25,40,7 disjoint internal paths of lengths 2,6,10 from each forward tap head to the next tap tail, and 25,585,7 paths at those lengths in the reverse direction. Keep all head and tail ports distinct; tails have no outgoing baseline edges. The baseline is a simple unweighted DAG, supports exactly the advertised path matrix, and the tap edge contributes the extra T. Negative coefficients were represented by nonnegative path counts modulo 625. A unit diagonal route can be included independently if desired. The example can replace each dedicated route bank by a smaller binary ladder, but no optimal footprint is claimed.

The obstruction uses both truncations: 625 hides the lower-degree coefficients of the pair product, while the degree cutoff hides its first unit coefficient. All surviving Hamiltonian terms cancel. It is outside the common-height theorem, and outside the order-three southwest-corner condition, because the least degree and least valuation live on different coefficients. Thus a shortest-cycle test alone cannot certify arbitrary ungraded modular path-matrix independence.
