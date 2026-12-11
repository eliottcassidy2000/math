# A multiscale converse for the Erdős 50 finite-head tangent test

The [finite-scale tangent reduction discussed in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797020911606359) used a cutoff of order log(1/h)/h because the discarded tail had to miss the h window with probability 1−o(h). One can instead control the local *head mass encountered by a translated tail*. This gives a two-way criterion at cutoff as low as c/[h log(1/h)], for every fixed c>0. The argument is an abstract nested-chart lemma.

## Lemma

Let S_n be increasing partial sums of independent nonnegative summands, S their finite limit, T_n=S−S_n, and h_n=2^(−n). Suppose T_n/h_n→0 in probability, sup E T_n/h_n=C₀<∞, and Pr(T_n>δ)=o(h_n) for each fixed δ>0. At a fixed x and D≥0, the following are equivalent:

1. The distribution function of S has finite derivative D at x.
2. For every bounded half-open interval I, h_n^(−1) Pr(S_n∈x+h_n I)→D|I|.

Here subsets of summands not yet taken are independent of the head wherever they are used.

### Propagating local mass from each head to all finer heads

Assume (2). Choose a fixed A≥4 so large that 4C₀/A<1/2. For all n≥m we first get

    Pr(|S_n−x|≤A h_m) ≤ C h_m.

Use induction in m from coarse to fine. Write S_n=S_m+U with U≥0, independent of S_m and dominated by T_m in the natural coupling. For U≤A h_m, the central event forces |S_m−x|≤2A h_m, of mass at most M h_m by (2) with a slightly larger interval. For larger U, choose the smallest coarser dyadic radius r≥(U+A h_m)/A; then r≤4U/A. The shifted interval for S_m lies inside |S_m−x|≤A r. Its mass is at most C r by the earlier scale (or by the bound 1 for large radii). Averaging gives M h_m+(4C₀/A) C h_m. Take C large enough for the finitely many starting scales and for this induction. Enlarging constants gives a uniform O(r) bound for arbitrary centered radii and any finer head.

### Propagating the absence of small clusters

For 0<ε≤1 define

    Ω(ε)=limsup_m sup_(n≥m, |a|≤A)
         Pr(S_n∈x+h_m[a,a+ε])/h_m.

It is finite by the preceding bound. In the same decomposition, U≤η h_m expands the original test to an interval for S_m of length at most (ε+η)h_m, on a fixed compact set of normalized endpoints. The convergence in (2) is uniform for those endpoints by monotonicity and a finite grid, so the contribution to Ω is at most D(ε+η). If η h_m<U≤(2A+2)h_m, the head has mass O(h_m) in the entire relevant compact interval and Pr(U>η h_m)=o(1) uniformly in n. For larger U use the smallest coarser dyadic r≥[U+(A+1)h_m]/A, with r≤4U/A. The shifted test then starts at a normalized address in [−A,A] at scale r and has length at most εr. If the index of r is sufficiently large its mass is at most [Ω(ε)+δ]r for arbitrarily small fixed δ; note that the chart S_m is itself finer than r. Otherwise U exceeds a fixed positive threshold, giving o(h_m). Let η and δ decrease to zero. This proves

    Ω(ε) ≤ D ε + (4C₀/A) Ω(ε), hence Ω(ε)=O(ε).

Closed or open endpoints cause no problem in this step: the own-chart limit is diffuse, and the limsup bound for a slightly enlarged interval gives the same result.

### Recovering the full tangent

Write S=S_n+T_n. For T_n≤η h_n use the usual expanded and contracted test. For η h_n<T_n≤M h_n use the uniform mass bound and the vanishing tail probability at scale h_n. For T_n>M h_n use the same coarser dyadic r of size comparable to T_n/A: the shifted test for S_n now has relative length O(A/M), and the oscillation bound above applies uniformly on sufficiently fine r. Its contribution divided by h_n is O(Ω(O(A/M)) E T_n/h_n), which tends to zero on sending M→∞. The finitely coarse remaining radii cost o(h_n). This proves the S-tangent at dyadic scales. Uniformity on compact endpoints gives the full derivative, since every intermediate scale is a bounded multiple of a dyadic one.

Conversely suppose (1). A short head interval at displacement t from x maps into its h_n-expansion under T_n≤h_n, an event of probability tending to one. The derivative expansion bounds the resulting S mass by O(h_n)+o(h_n+|t|) uniformly as h_n+|t|→0. For any fixed bounded test, integrate this over T_n>η h_n: the O(h_n) term is o(h_n), the remainder is at most a modulus tending to zero times E(T_n+h_n)=O(h_n), and tails bounded away from zero cost o(h_n). Expanded and contracted tests then give (2). In the totient application the necessity direction is also covered by [a stronger one-sided cutoff result](https://github.com/eliottcassidy2000/math/commit/dab4eb54c91b1f39d1c93e34d982b8f6f591486f). The new point is the converse at a much shorter head.

## Application to Erdős 50

In the log-coordinate form of [Erdős's totient distribution problem](https://www.renyi.hu/~p_erdos/1938-09.pdf), use independent X_p of mean 1/p and summands X_p log[p/(p−1)]. Take all primes at most Y_n=c/(h_n log(1/h_n)) in S_n (modify finitely many cutoffs if necessary). Then E T_n=O(1/(Y_n log Y_n))=O(h_n), and E T_n²=O(1/(Y_n² log Y_n)+h_n²)=O(h_n² log(1/h_n)). Thus fixed macroscopic jumps cost o(h_n) by Markov on the square. Also T_n/h_n→0 in probability: between Y_n and K Y_n the probability of any mark is O_K(1/log Y_n), while above K Y_n the normalized mean is O(1/K). First let n→∞, then K→∞. Thus all three lemma hypotheses hold at every c>0. The exact head weights are product_(p≤Y_n)(1−1/p) divided by product_(p in the head)(p−1), as before. Relative to the earlier two-way cutoff the number of prime ports is reduced by the square of the logarithm, up to constants. This is a finite-head equivalence, not an exclusion of positive derivatives.
