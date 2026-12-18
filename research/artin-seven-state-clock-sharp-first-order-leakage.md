# Sharp first-order leakage when a seven-state clock is shortened

Normalize the frequency spacing to 1. Let E(T) be the smallest maximum modulus of the 18 off-diagonal characters for {0,1,2}, using at most seven atoms and X,Y≥0, X+Y≤T. With T*=18π/7, the [seven-state rigidity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/081188d50b8f0e2c6b8f8d6c755b802cfc9b815c/sources/artin-three-harmonics-seven-atom-rigidity.md) and its [linear stability](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b7e23ce506280117bdd4e6ef7abaa3b358e22/abstract-concepts/artin-seven-atom-linear-rigidity-and-report-budget.md) can be sharpened to

    E(T*−ε) = C ε + O(ε²),   C = 0.0994839587018… .

C is given exactly by a six-by-six trigonometric matrix below. At leading order an optimal deformation balances the magnitudes of three distinct report types. This only applies to seven atoms.

## The tangent problem

Put h=2π/7. In barycentric phase coordinates (X,Y,T−X−Y), the shortest exact clock is the equal-weight law on the three cyclic rotations of A=h(0,4,5), the three rotations of B=h(1,6,2), and the center G=h(3,3,3), or its mirror. To see there are no other lifts at the shortest horizon, the minimum X and the minimum Y must each be zero (otherwise translate and shorten). With slope s=2 or 4 the least nonnegative grid residues then have form (j,sj+t mod 7). Checking t=0,…,6 gives only (s,t)=(2,4),(4,5) with max sum ≤9. Each listed point has slack at most six ticks, so no individual coordinate can wrap upwards by seven ticks.

Take tangent changes at the listed seven points. Every row of the barycentric tangent array sums to −1, and at each zero coordinate the tangent must be nonnegative. Average the tangent array and the tangent weights under cyclic rotation of the ports and the corresponding cyclic relabeling of the seven atoms. The permutation leaves the reference clock fixed. It permutes the tested characters up to harmless unit factors or conjugation, so by convexity the maximum first-order modulus cannot increase. This is an average of *tangents*, not a mixture of clocks that could spend extra atoms.

After averaging, the center moves by (−1/3,−1/3,−1/3). Describe the deviations of the A and B orbit representatives from that uniform motion by two independent coordinates each, with the third minus their sum. Adjoin the changes to the total weights of A and B (the center receives their negative sum). Let p∈R^6 be these coordinates in that order. The only inequality is p_1≥1/3, from A's zero entry. Uniform movement by −1/3 contributes zero to the differential of all the tested moments, because those moments were zero.

The three complex reports are the first and second marginal harmonics and the oriented difference harmonic E exp(i(X−Y)). General barycentric S_3 variants of a spectral triple are represented either by a marginal, or by a difference; here only C_3 is averaged, so the difference is genuinely complex. For a representative z=(z_0,z_1,z_2), define the three-vector

    F(z) = (mean_j exp(i z_j), mean_j exp(2i z_j),
            mean_j exp(i(z_j−z_(j+1)))).

Write real parts followed by imaginary parts within each pair. Build the six-by-six matrix M whose first four columns are (3/7) times the derivatives of F at A and B in directions (1,0,−1), (0,1,−1). Its last two columns are F(A)−F(G) and F(B)−F(G). It is invertible: a vector in its kernel would give a phase tangent annihilating all 18 reports, hence a common translation by the nine-coordinate rigidity. No nonzero common translation is cyclic invariant with its barycentric coordinate changes summing to zero.

Let ℓ = e_1^T M^−1, and break ℓ into three consecutive real pairs ℓ_j. In report coordinates r=Mp the constraint is ℓ·r≥1/3, and the objective is max_j ||r_j||_2. Cauchy–Schwarz on each pair gives

    C = 1/[3 (||ℓ_1||_2 + ||ℓ_2||_2 + ||ℓ_3||_2)].

It is attained by taking all three report-pair norms equal to C and choosing their directions parallel to ℓ_j. For a numerical check the pairs of ℓ are approximately (−.5264844,1.4355596), (.5707276,.7582826), and (−.8602056,−.1459672).

## Transfer back to actual clocks

For the upper bound move points and weights linearly by the minimizing tangent. Zero entries stay nonnegative, positive entries and all weights remain positive for small ε, and each barycentric triple sums to T*−ε exactly. Taylor expansion gives E≤Cε+O(ε²).

For the lower bound consider minimizing clocks with ε→0. The upper bound makes their leakage O(ε). By compactness and exact rigidity their limiting lifts are shortest clocks of the form listed above. The linear stability theorem matches labeled phases and weights within O(ε) of the exact coset modulo translation. The two small translation parameters are themselves O(ε): the two zero-coordinate constraints bound each below by −O(ε), and a point of maximal original sum bounds their sum above by −ε+O(ε). Thus the divided displacements are bounded, satisfy the tangent inequalities exactly, and Taylor expansion has uniform O(ε²) remainder. Averaging them in the tangent problem gives the lower bound Cε−O(ε²). This prices finite named-spectrum leakage and does not locate any spectral zeros.

## One missing report permits shortening without any retained leakage

The full nine-complex-coordinate version of the constant was independently obtained in the [inverse Fourier calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/68682625bb8d48d4015e342cf153c36320ff9092/abstract-concepts/artin-seven-atom-linear-rigidity-and-report-budget.md#sharp-first-order-leakage-below-the-optimal-seven-atom-horizon). The reduced matrix separates its coefficients into three types, with a concrete consequence for erasures.

If a single complex report (together with its conjugate) is omitted, every retained report can remain **exactly zero** at horizon T*−ε for sufficiently small ε. Among such seven-atom clocks, the smallest modulus of the omitted report has expansion

    ε/||ℓ_j||_2 + O(ε²),

where j is its type: first marginal, second marginal, or oriented difference. The three leading slopes are about 0.6540, 1.0537, and 1.1461 respectively.

Indeed the derivative of the translation-invariant required horizon is the derivative of max(X+Y)−min X−min Y. The extrema are unique at the reference law for each of the three quantities. In fixed barycentric charts, its negative is the sum of the three perturbations at zero entries of A's rotations. The pullback of that linear functional to the nine complex reports is cyclic-invariant (negating a representative only conjugates the report). Each of the three report types forms one orbit of size three, so the magnitudes of the three corresponding coefficients are equal. On the cyclic-invariant tangent subspace the pullback is 3ℓ·r, so the coefficient magnitude of each *individual* report of type j is ||ℓ_j||_2. It follows that a single missing coordinate can buy at most that much shortening per unit leakage. To attain it, vary only that coordinate, along the direction maximizing the negative horizon derivative. The local inverse theorem gives an exact phase clock with all retained coordinates zero; recenter the two coordinate minima at zero and invert the resulting scalar horizon function to achieve shortening ε exactly. Compactness and linear stability reduce any competing O(ε)-leakage clock to these same neighborhoods, including the mirrored chart.
