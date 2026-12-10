# The squared rectangle can only collapse when both axes reach the Frobenius aperture

This sharpens [Gauss's square-window cutoff](slack_seminar_rectangle_eight_distance_invisible_all_finite_characteristics_20261210.md#exact-finite-aperture-crossover). For odd p use f=1+X+Y−XY and F=f². On output exponents in an axis-aligned box of widths N_x,N_y≥2 the tied distance is
- **8** if min(N_x,N_y)<p (even if the other axis is arbitrarily large);
- **4** if min(N_x,N_y)≥p.

Here width is maximal exponent minus minimal exponent, so an ordinary rectangular input with bounds R_i has N_i=R_i+2. The estimates are for multiples with the indicated output widths; for rectangular input the attaining examples use multipliers within its bounds.

## Exact obstruction below the smaller width

By symmetry let the x width be less than p, and suppose a nonzero multiple g of F has at most seven terms. The highest and lowest Y-coefficient polynomials each have an edge double root at X=1 or X=−1: this follows by taking the highest or lowest Y-degree part of the product. Since the x-exponents have gap strictly below p, no binomial on that edge can have a nonzero double root. Thus each extreme Y row has at least three terms, leaving at most one interior term in the whole polynomial. After removing monomial shifts write

`g=A(X)+B(X)Y^N`, or `g=A(X)+C(X)Y^j+B(X)Y^N`, 0<j<N,

where C is a single nonzero monomial. We may assume all x exponents are between zero and the smaller width. In the rational function field, f is a linear factor in Y with root R=−(1+X)/(1−X). A multiple of f² satisfies g(R)=g'(R)=0.

With just two rows, the derivative requires p|N, and then A=−BR^N forces the order of A at X=−1 to be at least N≥p, impossible. With a middle term the derivative condition is
`N B R^N + j C R^j =0.`
If exactly one of N,j is divisible by p, this is impossible. If neither is, it forces B to be a nonzero scalar times C R^(j−N); that is impossible because R has a simple zero at X=−1 and a monomial C does not vanish there. Thus both are divisible by p. The undifferentiated equation then forces A to vanish at X=−1 to **exactly** order j: the C-term has order j, whereas the B-term has order at least N>j. Again j≥p contradicts the x-width cap. This rules out every weight≤7 multiple, independently of the amount of room in the other direction.

The word F itself has eight taps in odd characteristic and fits any box of widths at least two. Once both widths are at least p, f^p gives exactly four taps and is attained by a multiplier of widths p−2. Fewer than four are impossible by the four persistent Newton edge directions. Thus no intermediate distance can occur, even in a highly anisotropic placement box.
