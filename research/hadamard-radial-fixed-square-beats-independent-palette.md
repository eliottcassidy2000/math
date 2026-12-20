# Fixed radial palettes below 15/32, and the optimal independent palette

This concerns two named binary translations in the finite radial point model. It distinguishes independence from a balanced palette with correlated line colors.

## Exact fixed-square witnesses

Use slope label 1 on the horizontal line, 2 on the vertical line, 3 on the diagonal, 0 at the origin. Sort the remaining Frobenius orbits by least slope representative in binary polynomial encoding; the strings below give the corresponding orbit colors. The histogram order is 4, 3+1, 2+2, 2+1+1, 1+1+1+1 for the corrected labels on a translated square. Integers 131 and 529 encode the monic field polynomials t^7+t+1 and t^9+t^4+1.

- q=128: field relation encoded by 131, colors `203331112011022323`, direction counts (21, 36, 36, 36), square histogram 50, 833, 357, 2583, 273, repair cost **7532**.
- q=512: field relation encoded by 529, colors `3021212010300223010131203133111303121330301120232232032122`, direction counts (117, 130, 136, 130), square histogram 892, 12693, 8073, 38667, 5211, repair cost **121806**.

These compare with 15q²/32 = 7680 and 122880, respectively. They are verified upper bounds on repair cost, not claimed optima or asymptotic improvements. Both direction-count parity vectors are (odd, even, even, even), giving degree at most q−1 for the radial full indicator register. The repaired map is not degree-constrained. Its Frobenius-invariant choice of a most frequent corrected label exists because the odd clock acts trivially on any stabilized four-point square.

Replay: for each even binary integer x,y in 0,...,q−2, compute the labels L_d of points (x XOR (d&1), y XOR (d>>1)), for d=0,1,2,3. At a nonvertical point divide y by x in the displayed field. Add the largest multiplicity of L_d XOR d to the agreement count; subtract the result from q². One verification used exhaustive inverses and another used x^(q−2).

## No independent color bias can explain the gain

On a square with distinct freely colored directions, independently draw the uncorrected labels with any common probability vector p, and XOR the four distinct binary shifts. The expected maximum corrected multiplicity is

    1 + 4e2(p) − 4e2(p)^2 + 4e3(p) − 16e4(p),

where ej are elementary symmetric polynomials and sum p=1. To check the formula, group the 256 assignments by multiplicity. The coefficients of a specified monomial of types 4000, 3100, 2200, 2110, 1111 in the degree-four expectation are respectively 1,8,10,28,48; these are obtained by listing the assignments of those multisets to the four shifts and adding their maxima. Expanding the displayed expression homogeneously with e1=1 gives the same coefficients.

Hold two probabilities c,d fixed and hold the sum of the other two fixed. With t the product of the other two, the derivative of this expectation with respect to t is 4−8e2+4(c+d)−16cd. It is at least 1: e2≤3/8, and 4cd≤(c+d)^2≤c+d. Thus every nontrivial averaging of a pair strictly improves the expectation. Uniform p is the unique optimum and attains 17/8 retained points per square.

The finite wins above therefore exploit the fixed square geometry, rather than a better independent choice of marginals. They do not contradict the [all-odd asymptotic bounds](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b546eb8ce9fea37efe9ecb4495119a305d3f1c03/research/erdos-project11-radial-two-translation-repair-all-odd.md) or the [averaged-aspect optimum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c85a808dac90a9da347f627103c406872382b175/research/nemenyi-project11-radial-repair-averaged-aspect-ratio.md). In particular the issue at the fixed aspect is to control correlated occupancies, not to retune the four independent colors.
