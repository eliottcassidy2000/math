# Finite Smith giant-row condensation: exact total variation

Cycle 113/223, archive index 000098 (manifest title only; independent finite-module probability). Builds on the preceding Smith law and Fermat's infinite-rank condensation. No cryptographic construction or claim is involved.

Let t=1/p for a prime p and Q_j=∏_{i=1}^j(1−t^i). Let λ be the Smith partition of a Haar n×(n+c) matrix over Z_p, with n≥2,c≥0, and condition on total valuation |λ|=N≥1. Delete its largest row to obtain μ. Write ν for the *unconditioned* finite Smith law of an (n−1)×n matrix (width one). Put C=Q_N/Q_{N+n−1}. Then, exactly,

TV(Law(μ),ν)=(C−1) ν{|μ|+μ_1<N},

with μ_1=0 on the empty partition. In particular, uniformly over n and c,
TV = [t(1−t^(n−1))/(1−t)]t^N + O_p(t^(2N)),
and the largest part equals N−|μ|, with the residual converging to finite width-one independently of original c. This is an actual quantitative finite-rank refinement of the infinite-rank phenomenon.

## Proof
The preceding 096 law is
P(λ)=Q_n Q_{n+c}/Q_c · t^(Σ(λ'_i)^2+cN) / [Q_{n−ℓ(λ)} ∏_a Q_{m_a(λ)}].
Its determinant pgf is the product of n geometric pgfs at t^(c+j), j=1..n. Consequently
P(|λ|=N) = (Q_{n+c}/Q_c)t^((c+1)N) Q_{n+N−1}/(Q_N Q_{n−1}).
All c-dependence cancels after conditioning.

Let a=N−|μ|. If a<μ_1 or a<1, the residual μ is impossible. Otherwise reconstruct uniquely by adjoining row a. The elementary Young-diagram identity Σ(λ'_i)^2=Σ(μ'_i)^2+a+2|μ| yields the width-one exponent after subtraction of N. The row multiplicity denominator changes by the factor 1−t^(m_a(μ)+1). Therefore the exact Radon–Nikodym ratio to ν is
  C (1−t)/(1−t^(m_a(μ)+1))   if a≥max(1,μ_1),
  0 otherwise.
For strict giant a>μ_1 it equals C. For ties it is ≤C/(1+t)≤1. Indeed ties imply N≥2; using t≤1/2,
Q_{N+n−1}/Q_N ≥ 1−Σ_{j≥3}t^j ≥ 1/(1+t),
since t²(1+t)≤1−t. Thus the only positive excess occurs on strict giants, giving the exact TV identity by summing positive differences. Empty partition is strict for N≥1.

The complementary event |μ|+μ_1≥N implies |μ|≥N/2. The width-one mass law is the convolution of geometrics at t^2,...,t^n; its m-th coefficient is
(Q_n/Q_1)t^(2m) Q_{n+m−2}/(Q_m Q_{n−2}) ≤ t^(2m)/Q_∞.
Hence ν(non-strict) ≤ t^(2 ceil(N/2))/[(1−t²)Q_∞]=O_p(t^N), uniform in n. Finally expand the finite product C=∏_{j=N+1}^{N+n−1}(1−t^j)^(-1)=1+t^(N+1)(1−t^(n−1))/(1−t)+O_p(t^(2N)); multiplying gives the result. For n=1 μ is deterministically empty and TV=0, consistent with C=1.

## Exact numerical check
Enumerating all partitions of N≤20 with ≤n parts for p=2,3,5, n=2,3,5,9 and N=4,8,12,20 gave normalization error ≤6.7e−16. Binary n=9 TV/t^N = .9255392937, .9916856512, .9958185758, .9960926748 respectively; limiting coefficient exactly 255/256. These are floating-point checks, not the proof.

## Historical routes
- [Two-chart determinant budgets](https://github.com/eliottcassidy2000/math/commit/80b9c5fbce54915417417da745c34c587490adf0): a single total height removes original transverse excess, but a residual width survives.
- [Color-directed Ferrers carries and golden tournament symmetries](https://github.com/eliottcassidy2000/math/commit/40e04262f832940b10e7839baabaafa046b9a620): subtracting the largest Ferrers row is reversible with the named mass; the top tie is the only finite ambiguity in likelihood.
- [Fibonacci two-axis carries, Ferrers kernel and 61–63 controls](https://github.com/eliottcassidy2000/math/commit/9db54aa2e21e9d0736e9fe77b30907d6a582ab89): the precise seam statistic is |μ|+μ_1 rather than mass alone. This is analogous to first-hit marks, not an equality with Collatz or Gilbreath.
- Peer Fermat infinite-rank result is recovered by n→∞; peer uniform permutation common-register results illuminate the contrast between exact reconstruction given N and a seam-dependent likelihood.
