# Chord-gap moments in the critical window at p=1

Write Y_m for the adjacent balanced-palindrome score gap divided by 2^(2m), with the same uniform adjacent-pair convention as [the Gaussian dyadic tail](https://github.com/eliottcassidy2000/math/blob/96ea93a2bfb15133e60e6d321050149ae8e5e8c3/research/weil-chord-palindrome-gap-tail-square-root-gaussian-cutoff.md). The [fixed-p moment transition](https://github.com/eliottcassidy2000/math/blob/c6318661d97a7adc18c7e9c46cd6795127339639/research/cauchy-chord-palindrome-fractional-moments-and-macroscopic-saddle.md) has a critical window of width 1/sqrt(m). For any fixed real λ, let p_m=1+λ/sqrt(m). Then

    E[Y_m^p_m] / sqrt(m)
       → (1/2) ∫_0^∞ exp(λ log(2) t - t^2/4) dt
       = (sqrt(pi)/2) exp(c^2) (1+erf(c)),  c=λ log(2).

In particular λ=0 recovers the mean constant. The dyadic mantissa phase does not disappear pointwise; its integral over each band contributes exactly 1/2.

## Domination for a moving moment

The dyadic tail note proves the limit for k/sqrt(m) in a compact range. To justify summing the exponentially tilted bands, one needs the following uniform envelope for integers k≥0:

    2^k Pr(Y_m>2^k) ≤ C exp(-c_0 k^2/m).

Here is a proof using the same pivot parameters A,B. Put r=max(A,B), b=min(A,B), and s=r+b+2. A contributing pivot needs r≥k-4, since its normalized score is at most 9·2^r. The fixed suffix likelihood, relative to 2^-s, is the required remaining binomial point mass divided by the original central binomial point mass. For a fair binomial with n trials its atom at distance h from the center is ≤C (n+1)^(-1/2) exp(-c h²/(n+1)). This follows by comparing successive binomial coefficients to the central one and multiplying the ratios. In this application h is at least (r-b-1)/2, up to a harmless truncation at zero.

When s≤m, the ratio is therefore ≤C exp(-c (r-b-1)^2/m). For b≤r/2, summing the fair suffix weights with r≥k-4 yields the claimed bound, using (r-b-1)^2≥c' r² for r≥4. For b>r/2, summing the additional geometric penalty 2^-b gives O(exp(-c'k)), which is no larger than the desired Gaussian envelope because contributing k≤m+4.

When s>m, the likelihood ratio has an extra factor at most C sqrt(m) instead of a constant. If b≤r/2 then r is of order m and the imbalance already makes the ratio exponentially small in m, absorbing that factor. If b>r/2, then b is of order m and its geometric penalty absorbs the factor instead. In both cases sum the remaining 2^-r over r≥k-4 as before. Adjusting absolute constants handles bounded m and k. The normalization from omitting the final address is bounded independently of m.

## Passage to the limit

For sufficiently large m, p_m>0 and the integral identity for a positive moment applies. The part x<1 contributes at most 1. The k-th dyadic band contributes

    p_m 2^{k(p_m-1)}
       ∫_1^2 y^{p_m-1} [2^k Pr(Y_m>2^k y)] dy.

For k/sqrt(m)→t>0 the bracket tends uniformly in y to exp(-t²/4)(1-y/3). The new envelope bounds the full band by C_λ exp(|λ| log(2) k/sqrt(m) - c_0 k²/m). This is integrable on the rescaled k-axis. Hence the normalized band sum is a dominated Riemann sum, with mantissa integral ∫_1^2(1-y/3)dy=1/2. Completing the square gives the formula. This is about the chord family's adjacent gaps, not about pruning, circle discrepancy or Chan–Pak coverage.

## Joint phase under moment weighting

Under the probability law tilted by Y_m^{p_m}, let K=floor(log_2 Y_m) and U=Y_m/2^K in [1,2). Then (K/sqrt(m),U) converges to an independent pair: the first coordinate has density proportional to exp(c t−t²/4) on t≥0; the second has density 2u/3 on 1≤u≤2. The unweighted rescaled mass inside a band has density exp(−t²/4)/3 in u, by differences of the uniform tail limit (which also rules out atoms at the band endpoints). Multiplication by the moment weight adds the factor u and the separate scale factor exp(c t). The same Gaussian envelope bounds the tilted band sum; bins with K<0 have total tilted weight at most 1. Division by the moment gives the joint limit. Thus the phase density of a sampled, moment-weighted gap is not the phase profile 1−u/3 of the survival function.
