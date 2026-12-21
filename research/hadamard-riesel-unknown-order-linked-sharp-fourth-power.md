# The sharp linked spectral margin with unknown clock order is fourth-power

For orders ≤N, inequivalent primitive linked pairs are separated by Ω(N^−4), and the exponent is sharp even if the two clock orders must be different. This sharpens the [initial fifth-power guarantee](./hadamard-riesel-unnamed-order-linked-read-error-margin.md).

The two observed moments determine the sum of the two cosines and the square of their width, with uniform Lipschitz constants in the data. If the sorted cosine coordinates move in the same direction, the sum records any changed coordinate, which has gap Ω(N^−3) by the Farey and sine bounds. Otherwise their intervals are nested. Work instead in folded angle fractions in [0,1/2]; these two intervals are still nested. If the outer interval contains 1/4, its cosine width is Ω(1/N): its angular width is at least 1/N and its midpoint has sine bounded away from zero. At least one endpoint moves, paying Ω(N^−3); nesting adds rather than cancels these endpoint changes in the cosine width. The squared width changes by Ω(N^−4).

If both intervals stay on one side of 1/4, reflect both about 1/4 if needed. Their folded coordinates are then in [0,1/4] and have common denominators d,e≤2N within the inner and outer pair, respectively. Write the nesting as
```
c/e ≤ a/d < b/d ≤ f/e
A = ae−cd ≥0,   B = fd−be ≥0.
```
The integer a is positive, since primitive roots never hit the folded endpoints. At least one of A,B is nonzero. The determinant identity is
```
aB+bA = d(af−bc) ≥ d.
```
The inner cosine width is ≳(b−a)(a+b)/d². The increase of width to the outer interval is ≳(aA+bB)/(d²e), since each endpoint shift pays the sine of its midpoint and the inner fraction is one of the two endpoints in that shift. Their product bounds the change of squared width below. Because (a+b)(aA+bB)≥bA+aB≥d and b−a≥1, the lower bound is Ω(1/(d³e))≥Ω(N^−4). The determinant prevents both endpoint movements from sitting at their individually worst Farey spacing in the badly conditioned regime of the quadratic.

For sharpness at *different* orders, use m²−2n²=−1 from the Pell progression starting (m,n)=(7,5) and multiplying repeatedly by a positive power of 3+2√2 equal to 1 modulo 6 in the rank-two integer ring. Then n is odd and m is prime to 3, so compare shear 2 at n and shear 3 at m, both at primitive frequency 1. Their angular square-sum difference is proportional to 5/n²−10/m²=−5/(n²m²). Taylor expansion of both linked reads gives O(m^−4); the lower bound gives the matching exponent. Exponential growth with a fixed progression ratio also gives the same order for the minimum up to any sufficiently large order budget.

This recovers the clock and shear up to sign/inversion, not the embedding or a Riesel covering.