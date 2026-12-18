# The single parity hole in the three-chart Witt cap cone

This is an extension of the [Chord lift and independent-cap dimension formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bce3adcf26e000e8857a8a853685687f64945f4f/sources/witt-conic-independent-cap-marks-finite-generators.md). It concerns only the generated weight-115 algebra, not all original Witt polynomials.

Sort the three nonnegative integer weighted-order demands as a≥b≥c. At product degree m the demands are feasible exactly when

    a+b ≤ 2m, except when a+b=2m and b=c is odd.

In particular the exact minimum degree is ceil((a+b)/2), plus one precisely if a,b,c are all odd and b=c. The real feasible cone is defined by nonnegativity and n_i+n_j≤2m for every pair. Its lattice holes are exactly the displayed exceptions; doubling always fills a hole, while any odd scaling preserves it.

## Proof

An admissible polynomial with exactly j factors of the marked conic has residual degree m−2j. Its restriction to the conic must have degree 2(m−2j) and vanish to orders (a−2j)_+, (b−2j)_+, (c−2j)_+. Conversely, if the sum of these three orders fits that degree, the chord lift supplies a polynomial with nonzero restriction and the specified orders. No extension is needed for an existence witness: prescribe the three rational points with those multiplicities, fill the remaining binary roots with a fourth rational point on the split conic, and pair them. Tangents handle repeated roots. The product of the corresponding lines, times Q^j, has the required marks.

Thus 2m must be at least the minimum, over even k=2j≥0, of

    F(k)=2k+(a−k)_++(b−k)_++(c−k)_+.

There is no need to impose k≤m separately: F(k)≥2k already ensures it. For 0≤k≤c, F=a+b+c−k; on [c,b], F=a+b; on [b,a], F=a+k; on [a,∞), F=2k. The minimum is a+b if [c,b] contains an even integer. Otherwise c=b is odd and k=b−1 attains a+b+1, the best possible. Since 2m is even, the sole added degree occurs when a+b is even in that exceptional case. The cone statement follows by doubling: every nonnegative integral point satisfying the pair inequalities becomes attainable at twice its marks and degree. For example (3,1,1) fails at m=2, whereas (6,2,2) works at m=4 as a conic times two copies of the first tangent. Raising only the smallest mark can create a hole: (3,1,0) works at m=2.

Independent exhaustive formula replay: 349,184 sorted tuples, all m=0…30 and 0≤c≤b≤a≤2m+1. For each tuple compare the inequality above with whether some j=0…floor(m/2) has 2(m−2j)≥Σ max(n_i−2j,0). This checks the piecewise minimization, not a second Witt-rank elimination.
