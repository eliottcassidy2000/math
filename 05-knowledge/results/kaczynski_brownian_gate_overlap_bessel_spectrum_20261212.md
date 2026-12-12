# Exact Bessel spectrum of the Brownian gate-to-gate overlap

2026-12-12. The [nearest-completion coupling](https://github.com/eliottcassidy2000/math/commit/0234c7234c801588ca62583da971dab5d63f8aef) and [gate-to-gate limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797057133256049) reduce the normalized distance to the supremum of a random signed overlap. The overlap itself has an exact covariance spectrum, and its high-frequency tail gives a quantitative finite-dimensional approximation to the limiting distance.

Take independent Brownian motions B_1,B_2, A_i(t)=B_i(t)−B_i(1)/2, S_i(t)=sign A_i(t), and extend the signs antiperiodically over one unit. Put C(u)=∫_0^1 S_1(t) S_2(t−u) dt. For positive odd n let

    κ_n = [2/(π n)] sin(π n/2) J_0(π n/2),    κ_(−n)=κ_n.

The odd modes e^(π i n t) form an orthonormal basis on [0,1]. In this basis C has coefficients shat_1(n) conjugate(shat_2(n)), mean zero, and covariance coefficients κ_n². In particular

    E[C(u)^2] = 1−8/π²,
    E[(C(u+h)−C(u))²] ∼ (8/π²) h² log(1/|h|).

It follows that this stationary overlap is not differentiable in mean square, although its normalized mean-square increments almost have the differentiable scale. No sample-path nondifferentiability assertion is needed.

## Proof and the next constant

The normalized Gaussian correlation of A at lag x∈[0,1] is 1−2x; the rotational Gaussian quadrant identity gives the sign covariance K(x)=(2/π) arcsin(1−2x). The covariance extends evenly and antiperiodically, so K's odd Fourier coefficients are real. Integration by parts gives

    κ_n = [2/(π² n)] ∫_0^1 sin(π n x) / sqrt(x(1−x)) dx.

Substitution x=(1+t)/2 and the [Bessel integral](https://dlmf.nist.gov/10.9) yields the stated J_0 formula. The sign fields are stationary for antiperiodic shift because their underlying Gaussian covariance is; Fourier coefficients at distinct frequencies are uncorrelated. Independence of the gates squares the spectrum in the overlap. Parseval gives E[C²]=∫_0^1 K²; substituting the arcsine angle evaluates this as 1−8/π².

The [large-argument Bessel expansion](https://dlmf.nist.gov/10.17) gives κ_n=(2√2/π²)n^(−3/2)+O(n^(−5/2)) for odd positive n. Write a=8/π⁴ and r_n=κ_n²−a/n³=O(n^(−4)). Then the increment variance is exactly 4Σ_(n>0 odd) κ_n²(1−cos(πnh)). For S(x)=Σ_(n≥1)(1−cos nx)/n³, twice integrating S''(x)=−log(2 sin(x/2)) gives

    S(x) = (x²/2) log(1/x) + 3x²/4 + O(x⁴).

The odd sum is S(x)−S(2x)/8. Since Σ n²|r_n|<∞, this also supplies the exact next term h²: its coefficient is

    (8/π²)[3/2+log(2/π)] + 2π² Σ_(n>0 odd) n² r_n.

All statements are for the continuum gate limit.

## Certified spectral truncation of the limiting distance

Let C_L keep the odd modes with |n|≤L. The omitted mean-square energy is asymptotic to 4/(π⁴ L²), by the odd-mode density and κ_n²∼a/n³. More strongly, independence and Cauchy–Schwarz give E|shat_1(n) conjugate(shat_2(n))|≤κ_n. Absolute summability then holds almost surely, and

    E sup_u |C(u)−C_L(u)| = O(L^(−1/2)).

Consequently the normalized limiting distance (1−sup|C|)/2 can be replaced by its first L Fourier modes with an explicit-order L¹ error; this does not assume Gaussian or independent modes. Also E[sup|C|]≥E[C(0)²]=1−8/π² since |C|≤1, so the mean limiting distance is at most 4/π². The exact supremum law is not determined by its covariance.
