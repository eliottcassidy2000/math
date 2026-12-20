# Singleton-prime overlap: all sublinear widths and a macroscopic phase profile

Let L(n,k), M(k), and μ(k) be the actual overlap loss, unrestricted CRT maximum, and separate-residue mean in [Neményi's theorem](https://github.com/eliottcassidy2000/math/blob/205fdb4f5d559b1c0b6b9e347895b653cc2bf5d9/research/nemenyi-erdos935-typical-overlap-versus-crt-maximum.md). This extends the unconditional overlap law; it does not verify a height input or settle Erdős 935.

**Sublinear widths.** For k→∞, k=o(X), n uniform in the integers [X,2X), (M(k)−L(n,k))/k converges in probability to γ+1−log 2.

**Macroscopic widths.** Uniformly for X/(log X)²≤k≤CX and X≤n<2X, with C fixed,

    (L(n,k)−μ(k))/k = F((n−1)/k) + o(1),
    F(a) = ∫₀^(1/2) h_a(u) du + 2∫_(1/2)^1 h_a(u) du,
    h_a(u) = floor((a+1)/u) − floor(a/u) − 1/u.

The function is continuous for a>0 and is O(1/a) at infinity. For k=X, its values at a=1 and 2 are respectively γ+log 2−4/3≈−0.0629705 and γ+3 log(3/2)−109/60≈−0.0230557. Thus the limiting law at k=X is not a constant: the CRT saving converges in distribution to γ+1−log 2−F(U), where U is uniform on [1,2].

## Method 1: separate prime squares from the Fourier bandwidth

For p<k write T_p for the number of multiples of p in the block. For p≤√k retain the exact loss coefficient Y_p, which has period p². For √k<p<k replace Y_p by Z_p=T_p−1[T_p=1], of period p. Its error in absolute value is at most the number of p²-multiples in the block: if T_p≥2 every such multiple removes an individual singleton, while for T_p≤1 both losses are zero. The expectation of the aggregate weighted error is O(√k+k/√X) for k≤CX: only p≤√((2+C)X) can contribute, each site has average at most 1/p²+1/X, and Chebyshev bounds the sum of log p. The separate-residue means differ by O(√k) as well.

Center all the retained coefficients at their full-period means. The centered trigonometric expansion then only uses reduced fractions with denominator p²≤k for small p and p<k for large p. Nonzero frequencies for distinct primes cannot match. Parseval and the uniformly bounded ranges give squared coefficient norm O(k log k). Distinct frequencies are at least 1/k² apart, so the dual [Montgomery–Vaughan large sieve](https://doi.org/10.1112/S0025579300004708) bounds the actual mean square by O((1+k²/X) k log k). Thus the centered part is o(k) in probability for k≤X/(log X)². Markov absorbs the omitted squares, yielding L=μ+o(k) in probability in this range.

## Method 2: floor the large-prime occupancy before averaging

For k≥X/(log X)² put y=X/(log X)^4. The centered contribution of p≤y is O(y)=o(k) pointwise, since |Y_p−μ_p|≤3. For p>y no p² can divide a site. Put a=(n−1)/k; then T_p=floor((n+k−1)/p)−floor((n−1)/p). For p≤k/2 the loss is T_p, and for k/2<p<k it is 2T_p−2 because T_p is either one or two. After centering the separate-residue means, the coefficient is h_a(p/k) or 2h_a(p/k), respectively, up to O(k/p²+1/p). The sum of these errors is O(k/y+log k)=o(k).

To pass to integrals, express the T_p term as a sum over multipliers j≤(2X+k)/y=O(log⁴ X) of prime intervals (n−1)/j<p≤(n+k−1)/j, cut at y,k/2,k. The classical quantitative prime number theorem θ(t)=t+O_A(t/(log t)^A), for instance with A=10, replaces each interval sum by its length with aggregate error o(k). Partial summation does the same for k/p. Extending the centered integral down to zero costs at most 2y, since |h_a|≤1. This proves the uniform profile formula.

Continuity follows by dominated convergence, since the discontinuities in u for any fixed a lie in a countable set. Also h_a(u)={a/u}−{(a+1)/u}. The bounded primitive of {t}−1/2, after t=a/u and integration by parts, gives ∫₀^b({a/u}−1/2)du=O(b²/a). This proves F(a)=O(1/a), giving the remaining sublinear widths. For the two exact evaluations, if r=a/b is a positive integer then summing over unit intervals gives

    ∫₀^b({a/u}−1/2)du = a(H_{r−1}−log r−γ)+b/2.

Lastly, insert Neményi's M−μ=(γ+1−log 2+o(1))k. The same prime local means are used throughout; the macroscopic shift comes only from the deterministic integer-multiplier boundaries.
