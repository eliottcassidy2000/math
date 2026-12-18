# Gaussian digit tails for actual twin primes with two radix marks

Freeze the prefix and suffix of a nonnegative binary integer n, leaving a contiguous k-bit block free. Let w be its weight. For any fixed η>0, any odd modulus M≤2^((1/2−η)k) with at most two distinct prime factors, and any residue a modulo M, the number of actual twin starts in that class with |w−k/2|>R√k is

    O_η(exp(−c R²) 2^k / (M k²))

for R≥0, with absolute c>0. No distribution law for twin primes is assumed. The suffix can include the carry tape and the estimate permits prime-power marks.

## Proof

Split the free block into contiguous halves of lengths floor(k/2) and ceil(k/2). A deviating word has at least one half deviating by more than R√k/2 from its own mean. For a half of length d, Hoeffding gives O(2^d exp(−cR²)) such assignments. Fix one such assignment, leaving l=k−d bits in an uninterrupted block. Write n=A+2^s y with 0≤y<2^l. The mark fixes one y-class modulo M because M is odd. On substituting y=y₀+Mt the problem is two affine forms differing by 2 on an interval of N=2^l/M+O(1) consecutive t.

At every prime ℓ not dividing 2M, both roots exist and are distinct. The squarefree sieve count is N·2^ω(d')/d'+O(2^ω(d')) for d' coprime to 2M. The [Selberg upper-bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) at a fixed sufficiently small power of N therefore gives O(N/log²N): the removed odd primes change the reciprocal sieve product by at most a constant (at most two factors), and the power cutoff absorbs the divisor-weighted remainder. Points where a prime value equals an excluded small prime are harmless, at most two possible t per sieve prime, absorbed at that same cutoff. Here log N≫_η k for k large. Multiplying by the number of fixed half assignments and summing the two choices of half proves the estimate. If more odd primes divide M, the identical proof gives the explicit extra factor ∏_{ℓ|M, ℓ>2}(1−2/ℓ)^(-1).

The split carries the key distinction from the digit fixed-point bookkeeping: a large digit-power tally deviation can be detected by one half while the other half retains an interval on which to sieve **both** forms. The proof works in a fixed base b with (M,b)=1 and the same exponent relative to b; a union bound treats the deviation of any of the b digit counts. This uses the adjacent free interval, not an assumption of independent digits among primes.

## Consequence for the weighted triangle

For distinct primes u,v>3 with uv≤exp(γk) and γ<(log 2)/2 fixed, impose u|n+1 and v|n+3. The two marks specify one residue modulo uv. Weighting by log u log v and summing contributes at most O_γ(exp(−cR²)2^k) outside the digit band: Chebyshev plus partial summation gives ∑_{p≤exp(γk)} (log p)/p=O_γ(k), so the two logarithmic sums cancel the k² denominator. In particular the tail is negligible on the 2^k scale at R growing arbitrarily slowly. This applies to the actual-prime count in the small fixed power range, complementing the [central rough-pair sieve](https://github.com/eliottcassidy2000/math/blob/e015ea79f9a2edee80d6b65d3751c5d54bad8665/research/hardy-littlewood-digit-histogram-two-radix-rough-pair-sieve.md). It neither yields a lower bound nor estimates the prime-weighted cancellation inside the central band. The exponent restriction records the uninterrupted-half argument; this proof does not reach an arbitrary larger radix product.
