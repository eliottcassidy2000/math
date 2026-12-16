# Uniform angular discrepancy of the Gaussian branch cube, even for adaptive apertures

[Fixed-cap moment rates](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d85605812dcf658bd99359c124d363f4993e29dd/sources/gaussian-branch-cube-all-absolute-moment-exponential-rates.md) and [almost-sure collapse for one indicator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/86f612a52c5f007e08f9104d7079a1cdc05c8361/sources/gaussian-branch-cube-fractional-moments-and-almost-sure-collapse.md) treat a specified event. One can take the supremum over **all circle intervals**, including intervals chosen after seeing all the branch angles, without changing the absolute-moment exponential rates.

In the coupled Haar model take independent uniform x,y_1,y_2,… on the unit circle, branches x+Σ ε_j y_j for ε_j∈{−1,1}, and their empirical probability measure μ_d. Write D_d=sup_I |μ_d(I)−|I|| over circular intervals, and T_d=2^(d/2)D_d. Then for all fixed q≥1,
$$
\lim_{d\to\infty}(\mathbb E T_d^q)^{1/d}
=C(q)=\mathbb E|\sqrt2\,\cos(2\pi Y)|^q .
$$
Furthermore, almost surely
$$
\frac1{\sqrt2}\le\liminf_d T_d^{1/d}
\le\limsup_d T_d^{1/d}\le\frac{2\sqrt2}{\pi}.
$$
Any collection of candidate acceptance sets consisting of at most k circle intervals is covered simultaneously by kD_d, for fixed k; no union bound over thresholds is necessary. This includes selecting a height threshold or a determinant improvement aperture from the data. For the [norm-five plus norm-eight aperture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f731904cbab07f53a83ef67a1108d99be8202a85/sources/two-anchor-gaussian-second-aperture-and-four-branch-excess.md), the event has at most six circular intervals throughout the stated range: each norm-eight diagonal window can split into two as the cap excludes its center, and the norm-five window has at most two pieces.

## Proof

Every nonzero Fourier frequency satisfies the product law
$$
2^{d/2}\widehat\mu_d(n)
=e^{-2\pi i n x}\prod_{j=1}^{d}\sqrt2\cos(2\pi n y_j).
$$
Its L^q norm is exactly C(q)^(d/q), independent of n. The interval discrepancy estimate of [Erdős and Turán](https://combinatorica.hu/~p_erdos/1948-02.pdf) gives
$$
T_d\ll 2^{d/2}/R+\sum_{n=1}^R \frac{2^{d/2}|\widehat\mu_d(n)|}{n}.
$$
Choose R=ceil(e^(2d)) and take L^q norms by Minkowski. This gives O((d+1)C(q)^(d/q)); the first term is exponentially smaller even at q=1, hence at all q≥1 by monotonicity of the L^q norm of the single cosine. Conversely integration by parts using the cumulative discrepancy bounds |μhat_d(1)|≤2πD_d. The first mode gives the matching lower L^q norm up to a fixed factor. This proves all the moment rates, without asserting a sharp prefactor for the supremum.

For the almost-sure upper rate use the q=1 bound and Markov: for each λ>2√2/π, the probability T_d>λ^d is summable. For the lower bound, the strong law on log|√2 cos(2π y_j)| applies since its logarithmic singularities are integrable. Its mean is −log(2)/2. The first-frequency bound then gives the lower exponent 1/√2. Neither argument requires the discrepancies at different d to be independent.

The same proof plus Chernoff and Cramér gives the exact right-tail large-deviation rate
$$
\lim_{d\to\infty}d^{-1}\log\Pr(T_d\ge e^{a d})=-I(a),\qquad
I(a)=\sup_{q\ge0}(qa-\log C(q)),
$$
for (\log C)'(1)≤a<\log√2. The upper bound uses the moment estimates for q≥1, which contain the optimizer on this interval; the lower bound uses the first frequency and the logarithmic cosine sum. The constant 2π does not alter that rate (sandwich a between a and a+ε). In particular the variance-scale rare alignments also govern the discrepancy optimized over all apertures in this tail range.

**Archive moves.** An [early tournament Burnside discrepancy](https://github.com/eliottcassidy2000/math/commit/9a2633098bfa25aa755f08aaf2d49b5a16d1af49) warns that orbit totals can change when the tested quantity changes. Here the quantity really is a supremum, so it is controlled directly instead of reinterpreting a fixed test. The [Paley Gauss-sum calculation](https://github.com/eliottcassidy2000/math/commit/a8711c01923e1b5727defb2b9a9330a0e3ba4c56) motivates isolating Fourier magnitudes by frequency; the cosine product makes that comparison exact here. The [bounded circle retiling search](https://github.com/eliottcassidy2000/math/commit/2dce86829a2615e018409e065b64069a1882469c) keeps every potential uncovered interval visible at once; the discrepancy estimate similarly retains all interval queries, without choosing the test in advance.

This is the high-dimensional limit of the already obtained Haar branch law at each fixed dimension. It is not an arithmetic rate uniform in the number of marked primes or a bound on any actual shtuka height.
