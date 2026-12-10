# Sliding-window energy removes the logarithmic loss in short double sums

December 10, 2026. [Euler's short-side collision reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796895064943419) pools geometric annuli. A direct moving-window quadratic form keeps the cumulative counting hypothesis without requiring every annulus to be individually populated. The cutoff improves from N exp(−O_g(G² log(2G))) to **N exp(−(8+ε)G²−O_ε(1))**. This controls a count of distinct short-side collision sums, not just the number of certificates.

Let A be a subset of the positive integers, write A(t) for its counting function, and suppose unordered sums (allowing a repeated summand) have at most g≥2 representations. Assume A(t)≥sqrt(t)/G(t) for all large t, with G nondecreasing and G(N)²=o(log N). For every fixed ε>0 and every large N there are
    ≫_(g,ε) N exp(−(8+ε)G(N)²−O_ε(1))
distinct sums ≤2N with two representations linked by a difference shorter than the same scale, up to the choice of its bounded multiplicative constant. If G is constant, this is a linear number of collisions witnessed on a scale exp(−O(G²))N. The bound also holds whenever G(N)²≤κ log N for fixed κ<1/[2(8+ε)], where its scale still dominates sqrt(N).

## A cumulative lower profile bounds the whole short-pair form

Truncate A to [1,N]. Write F(t)=#(A∩(t−H,t]) for this finite set. Its pair form is exact:
    ∫ F(t)² dt = H A(N) + 2 sum_(a<b≤N; b−a<H) (H−(b−a)).
Each point occupies an interval of length H on the t-axis; each pair's contribution is their overlap. Also ∫_0^t F ≥ H A(t−H) for H≤t≤N, since every a≤t−H has its full interval inside the integral.

On [0,N] take w(t)=1/sqrt(max(t,H)). Put L=log(N/H). Then ∫w²=1+L and integration by parts gives
    ∫_0^N w(t) F(t) dt ≥ (H/2) ∫_(2H)^N A(t−H)t^(-3/2) dt .
Cauchy–Schwarz gives the general local lower bound
    # short pairs ≥ [H/(8(1+L))] [∫_(2H)^N A(t−H)t^(-3/2) dt]² − A(N)/2 .
In particular this bound does not require a separate lower bound at every scale; it sees the integrated cumulative profile. Under the displayed hypothesis and H→∞ the bracketed integral is at least (L−O(1))/G(N), since sqrt(t−H)≥sqrt(t)(1−H/t). Consequently
    # short pairs ≥ H [L−O(1)]/(8G(N)²) − A(N)/2 .
The upper representation cap implies A(N)=O(sqrt(gN)), by counting all unordered pairs in [1,N] and the available sums ≤2N.

Choose H to be the integer part of N exp(−(8+ε)G(N)²−C_ε), with C_ε large enough. It follows that L≥(8+ε)G(N)²+C_ε, H≫sqrt(N), and there are at least (1+c_ε)H short pairs. This argument is equally valid along any N where the stated profile over [H,N] and the scale separation sqrt(N)=o(H) hold.

## From excess pairs to distinct sums

There are fewer than H possible positive gaps. If m_d counts short pairs with gap d, then ∑_d binom(m_d,2)≥∑_d(m_d−1)_+≥c_ε H. Two distinct occurrences (a,a+d) and (b,b+d) produce the distinct unordered representations (a+d,b) and (a,b+d) of the same sum. An unordered pair of representations admits at most two cross-matchings that give equal side lengths, including if one representation is a diagonal. Thus each sum accounts for at most 2 binom(g,2) witnesses. Dividing gives the claimed bound. In particular this extends the short-side reduction without needing to treat the optimal [nested finite repair problem](harmonic_erdos158_exact_worst_case_repair_via_augmented_euclidean_matching_20261210.md) as though it controlled arbitrary infinite sets.

The remaining issue is still to control the global supply of double sums under the cap. Stronger short-pair production alone does not rule out that supply.
