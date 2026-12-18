# Every fixed multi-digit Armstrong stratum is negligible in the twin deficit

Let A_k(X) count representations n≤X in any integer radix b≥2 with exactly k digits and n equal to the sum of their kth powers. Count representations, not just distinct n. For each fixed k≥3 and ε>0,
```
A_k(X) ≪_(k,ε) X^(1−(k−2)/(2k(k−1))+ε).
```
For k=3 a separate discriminant chart improves this to O_ε(X^(5/6+ε)). These counts need no primality assumption. The published [two-digit prime-marker bound](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md) handles the only other meaningful fixed length. One digit, allowed in arbitrary radix, marks every positive integer and is deliberately excluded.

## Fixed middle and low digits give a curve with no legal line

Write a for the leading digit and d_j for the others, 0≤j≤k−2. Set C=Σ d_j^k. Fix the k−1 lower digits, each at most X^(1/k), and keep b and a as the variables. They satisfy
```
a^k − a b^(k−1) − Σ_(j=0)^(k−2) d_j b^j + C = 0,
1 ≤ a < b ≤ X^(1/(k−1)).
```
No vertical line b=constant is a component, because the coefficient of a^k is one. On a putative line a=u b+v the degree-k coefficient forces u=0 or u^(k−1)=1. The degree-(k−1) coefficient is −v in the first case and (k−1)v in the second, so v=0. No such line meets the real region 1≤a<b. This excludes legal linear components even after factorization over the complex numbers.

Apply the [Bombieri–Pila integral-point bound](https://people.maths.ox.ac.uk/pila/Ovals.pdf) to each nonlinear component in the square of side X^(1/(k−1)); the weakest degree is two. One may use absolutely irreducible components, with any real points on genuinely nonreal components lying in intersections with their conjugates and costing O_k(1) by Bézout. The constants are uniform over the frozen digits for fixed k. There are O_k(X^((k−1)/k)) digit tuples, giving the exponent above. Digits greater than or equal to b can be discarded; including them in the frozen tuple count cannot hurt the upper bound.

## Three digits give an absolutely irreducible quartic

Write the fixed middle and last digits as d,c. The quadratic in b has discriminant
```
y² = 4a⁴ + 4(d³+c³−c)a + d²,    y=2ab+d.
```
The right side is a polynomial square over C only when d=0 and d³+c³−c=0: matching an arbitrary quadratic square forces its linear and constant coefficients to vanish. Those cases have c=0 or 1 and the original equation forces b=a, invalid. In every other case the displayed curve is absolutely irreducible of total degree four. Since a≤X^(1/3) and the right side is O(X^(4/3)), the (a,y) point lies in a square of side O(X^(2/3)). Bombieri–Pila therefore costs O_ε(X^(1/6+ε)) per fixed (d,c). The O(X^(2/3)) choices of (d,c) give the claim. An integral y determines b uniquely given a,d.

## What this says about the triangle-deficit route

For any **fixed finite collection of digit lengths at least two**, the union of prime marks through X has a power saving X^(1−δ) for some δ>0. At most twice as many twin starts have a marked endpoint, so their contribution is o(X/log²X); the unmarked starts must supply the leading twin constant. Likewise deleting all pairs of twin starts that contain a marked endpoint costs at most O(X^(2−δ)) from the [four-form separation identity](https://github.com/eliottcassidy2000/math/commit/18b975f1572787ac7538ddfabfc41dc9b765d951), negligible against X²/log⁴X. Fixed log windows with bounded weights are unaffected at leading order. This makes the all-radix digit patterns rigorous sparse controls rather than candidate sources of the missing main term; the cancellation for the complement is still open.

There is a distinct local consequence for the [genuine Gilbreath input cones](https://github.com/eliottcassidy2000/math/commit/d4d601585f9a7592d5a812aa1d0511b959610f30): for three-digit marks, a proportion o(1) of depth-d cells can see any mark at all if d≤X^(1/6−η) for fixed η>0. Each marked prime enters at most d+2 cones at that depth; use the three-digit bound with ε<η and the prime number theorem. This is a bound on marked incidence, not on the left wall or lengths of actual parity runs.

Archive distinctions used here: the [fixed-digit two-digit chart](https://github.com/eliottcassidy2000/math/blob/37c1239dfd9689979ad3f87cfb81ea69800b079b/research/weil-armstrong-all-inert-primes-erased-weighted-simplex.md) separates representations from values; the [squarefree carry tower](https://github.com/eliottcassidy2000/math/commit/38a546027f94c0a3bb88b44e030b30e1d341e00f) separates local admissibility from actual primes; the [window recovery theorem](https://github.com/eliottcassidy2000/math/commit/7ad653efb49d4f838c57464d592c8d3c3cb82538) prices the test on the surviving complement. The fixed-length constants above are not uniform as the number of digits grows.
