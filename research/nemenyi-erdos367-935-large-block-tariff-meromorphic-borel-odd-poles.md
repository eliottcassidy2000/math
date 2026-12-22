# Meromorphic Borel spectrum of the powerful-block tariff's logarithmic asymptotic

2026-12-22. Gauss established the large-block mean asymptotic; Hardy independently extended it to every fixed logarithmic order. Their constants are
C_j = integral_0^1 (-log x)^j log g(x) dx,
g(x)=a(a+1)(1-a*x) for 1/(a+1)<x<1/a, a>=1.
In the expansion of log M(n), the coefficient of n/log^(j+1)n is H_j=(j+1)!+C_j.

**New theorem:** the coefficient Borel transform
B(z)=sum_{j>=0} H_j z^j/j!
continues meromorphically to the entire complex plane. Its only poles are:
- z=1, principal part 2/(z-1)^2+1/(z-1);
- each positive odd z=2l+1, l>=1, a simple pole with residue 1/[l(2l+1)].
There are no even poles. In particular for each fixed L>=0, as j tends to infinity,
C_j/j! = j - sum_{l=1}^L 1/[l(2l+1)^(j+2)] + O_L((2L+2)^(-j)).
Hence H_j/j!=2j+1 - 3^(-j-2) - (1/2)5^(-j-2) - ... in the fixed-order asymptotic sense. The first two corrections are exactly the odd steps 3 and 5, rather than arbitrary fitted constants. The logarithmic expansion is Gevrey order one; its ordinary formal Borel transform has a positive-axis obstruction already at 1. No assertion of summability across that axis is made.

## Proof: periodic cells and complementary even cancellation
Change variables u=1/x, a=floor u, t={u}. Then
log g(1/u)=log u + log t + log(1-t/u)+log(1+(1-t)/u).
The first two terms are the smooth log u and an integrable period-one function log t with mean -1. For u>=2 expand the two remaining logarithms through any fixed power K:
sum_{k=1}^K p_k(t) u^-k + O_K(u^(-K-1)),
p_k(t)=((-1)^(k+1)(1-t)^k - t^k)/k.
On t in [0,1], the average of p_k is 0 for odd k and -2/[k(k+1)] for even k. This is an actual cancellation between the two complementary cell coordinates.

The Mellin generating function C(z)=integral_1^infty u^(z-2) log g(1/u) du initially converges on Re z<1, and has Taylor coefficients C_j/j! by dominated differentiation. The integral on [1,2] is entire. For each integrable periodic zero-mean function b(t), repeated primitives can be chosen periodic, bounded and zero mean. The tail integral of u^(z-2-k)b({u}) on [2,infinity) has entire continuation: integrate by parts N times. Boundary terms at 2 are entire polynomials times 2^z; the remainder is holomorphic for Re z<1+k+N. This applies both to log t+1 and every p_k minus its average.

Consequently the only polar terms in Re z<K+2 are the integrals of log u, of the constant -1, and of the averaged even powers:
1/(1-z)^2 - 1/(1-z) - sum_{2l<=K} (1/[l(2l+1)])/(2l+1-z).
Changing the finite lower limit only affects an entire function. The Taylor transform for (j+1)! adds 1/(1-z)^2, proving the stated Borel poles. Since K is arbitrary, no other poles occur.

For the sharper coefficient error without a radius loss, use the same decomposition in the original moment integral. The smooth contributions are exact since
integral_1^infty (log u)^j u^(-2-k) du = j!/(k+1)^(j+1).
Integrating the zero-mean parts against w=(log u)^j/u^(2+k) by parts N times bounds them by O_{k,N}(j!/(k+N+1)^j): derivative terms are u^(-2-k-N) times falling-factorial multiples of log^(j-i) u, i<=N, and each integral has exactly this bound with a constant depending on k,N. Boundary terms on [2,infinity) are O_{k,N}(j^N*(log 2)^j), negligible relative to j!/A^j for fixed A. The finite interval [1,2] is equally negligible, including its integrable logarithmic singularity. Expand through K=2L; the remainder is bounded by O_L(j!/(2L+2)^j), and for each zero-mean term choose N>=2L+1-k. The mean -1 contributes -j!, and log u contributes (j+1)!; dividing gives the asymptotic.

The meromorphic pole count is about the asymptotic coefficients of the collision tariff, not a proof of a pointwise upper bound for Erdős 367 or 935, nor a claim of a Riemann-zeta identity.

## Three archive routes
- [August elliptic S(k) Mellin identity](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332): encode a whole moment family using one function; here the exact same cell density yields the coefficient Borel transform.
- [March Todd/Bernoulli parity correction](https://github.com/eliottcassidy2000/math/commit/a9aa5f539e6a8cdf72db216b7cb9474d43e1c126): a parity cancellation belongs to its precise carrier, not automatically to every tournament invariant. Our even-power averages survive, leading to odd poles, by the explicit complementary coordinate formula.
- [December Pollock logarithmic singular Pell fibers](https://github.com/eliottcassidy2000/math/commit/85ebae34bac4ead23ebb269099e4992f4eafc35a): preserve separately the fixed-cell singularities and the aggregate scale. Here the integrable cell log singularities are isolated by periodic primitives, allowing the actual pole locations to be read exactly.
