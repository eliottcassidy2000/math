# Balanced Gaussian partitions: exact overlap correction at microscopic scale

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000066-pke-from-number-partitioning/README.md. Use only the abstract number partitioning model. We study Gaussian probability, not an optimization algorithm or a cryptographic claim.

Let n even, G_i independent standard normal, and consider the M=binom(n,n/2)/2 balanced sign vectors modulo simultaneous reversal. For fixed c>0, put ε=c sqrt(n)/M and let X count balanced partitions with |Σ s_i G_i|<=ε. Define λ=sqrt(2/π)c. Then
    E X=λ+O_c(M^−2),
    E[X(X−1)]/λ² =
       1 + 1/[2(n−1)] + 3(3n−8)/[8n(n−1)(n−3)] + O_c(n^−3).
In particular min balanced discrepancy has order sqrt(n)/M=Θ(n2^−n) in probability, in the usual tight-scale sense (small and large fixed multiples controlled). This is a second-moment statement, not a full Poisson limit or efficient partition algorithm. A common shift making all G_i positive changes no balanced discrepancy.

Proof. Each sign sum is N(0,n), giving first expectation by expanding normal density at zero. For two balanced vectors s,t let ρ=(s·t)/n. In terms of intersection J of their positive supports, ρ=4J/n−1 and J has mass binom(n/2,j)^2/binom(n,n/2) for independent uniform balanced signs. Sign reversal changes only sign of ρ, so any even function and the exclusion of equal/opposite gives the correct unordered partition-pair law. Distinct classes have |ρ|<=1−4/n. Normalized bivariate Gaussian density at origin is 1/(2π sqrt(1−ρ²)). On the tiny box [-c/M,c/M]^2, density relative to its origin differs from1 by O_c(n/M²) uniformly, since the inverse covariance norm is <=n/4. Thus normalized second factorial moment is E[1_{|ρ|<1}(1−ρ²)^−1/2]+O_c(poly(n)/M²).

Exactly Eρ²=1/(n−1): balanced sign coordinates have pair correlation −1/(n−1) and s sums zero. Fourth moment is
    Eρ⁴=(3n−8)/[n(n−1)(n−3)].
To check it, product of four distinct uniform balanced signs has mean 3/[(n−1)(n−3)], from coefficient of x^4 in (1−x²)^(n/2) divided by binom(n,4). Expand (Σs_i t_i)^4 by index multiplicities 4,3+1,2+2,2+1+1,1+1+1+1; contributions are n,4n/(n−1),3n(n−1),6n(n−2)/(n−1),9n(n−2)/[(n−1)(n−3)]. Summing and dividing by n⁴ gives formula (direct hypergeometric tests n4..20 agree). Centered hypergeometric overlap has Gaussian tail bound: from ratios of neighboring binomial coefficients and Stirling normalization its point mass is <=C n^−1/2 exp[−c0(j−n/4)^2/n]. Consequently Eρ⁶=O(n^−3) and Pr(|ρ|>1/2) exponentially small. The truncated factor is <=sqrt(n) outside the central range, so expand (1−ρ²)^−1/2=1+ρ²/2+3ρ⁴/8+O(ρ⁶) inside, with exponentially negligible missing diagonal and tail. This proves the claimed correction.

For the scale, union bound gives Pr(X>0)<=λ+o(1); Paley–Zygmund gives >=λ/(1+λ)+o(1). Sending c small and large separately controls both tails. The balanced count is smaller than the unconstrained count by Θ(n^−1/2), hence the scale carries an additional √n factor compared with unrestricted sign choices; this last comparison of first/second-moment scales need not assume independent sign sums.

## Archive roots
- [common-grid-peak-versus-parity-balance.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-grid-peak-versus-parity-balance.md): fresh chart balance changes the retained denominator peak; here the true balanced entropy has a √n price.
- [balanced-collatz-packets-polylogarithmic-terminal-steering.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-collatz-packets-polylogarithmic-terminal-steering.md): balanced packet orders can hide a translation, while the scalar partition only keeps balanced counts and exact inner-product overlap.
- [balanced-clock-exact-marked-cell-mass-dyadic-deletion.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md): the balanced all-cut exact pair correlation −1/(n−1) is literally the leading correction in the present Gaussian moment expansion.

Peer connection: the prior balanced shore and named partner clock have distinct retained modes. The fourth overlap term here is a named pair correction beyond the absolute first-moment count.
