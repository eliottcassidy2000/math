# The center–singleton budget for positive Pollock density

December 10, 2026. The [center-bank theorem](pollock_prime_center_bank_positive_density_cauchy_20261210.md) optimized the bank of common pair centers with an essentially unrestricted singleton. Here both banks are explicitly budgeted. For prime centers the joint budget is sharp up to constants. This concerns positive density, not every target.

Let X be large, R=X^(1/3), L=log X. A center a and a singleton c produce

    4T(a)+T(c)+a(u²+v²),    0≤u,v<a,    T(x)=(x³−x)/6.

Let K be the number of distinct available prime centers and J the number of distinct available singleton indices. In any palette supporting a fixed positive proportion of [X,2X], necessarily

    K J ≫ R√L.

Even with every prime center available, J≫L^(3/2) is necessary. Conversely, for any integer J with C L^(3/2)≤J≤floor(R/100), one can cover at least cX integers using J consecutive singleton indices and K≍R√L/J prime centers. The constants C,c are absolute. In particular the minimum order of the singleton budget alone is (log X)^(3/2), whereas the minimum center budget alone is √log X.

## Necessary bounds

Any contributing center satisfies a≪R, as the baseline 4T(a) is nonnegative and exceeds 2X beyond this range. For fixed a,c there are O(a²/√log(2a)) possible exact offsets by Landau's estimate, hence at most O(R²/√L) targets. Multiplication by KJ proves the product bound. If all primes a≪R are available, summing the same bound over the O(R/L) eligible centers gives O(X/L^(3/2)) targets for each fixed c. Summing over c proves the singleton lower bound. The analogous single-center bound with c unrestricted gives the √log X lower bound on K.

## Sufficiency across the whole tradeoff

Take Y=floor(R/100), prime centers in [Y,2Y], and singleton indices in [ceil(2R),ceil(2R)+J−1]. All these sums with u²+v²≤(a−1)² lie in [X,2X] for sufficiently large X. Choose one c per attained residue mod a. Since J≤a and a cubic fiber has size at most three, each center retains ≫J distinct singleton classes. Its set E_a has size ≍JY²/√L.

For two distinct prime centers the overlap analysis of [the logarithmic-endpoint sieve](pollock_center_bank_cubic_step_endpoint_cauchy_20261210.md) gives

    |E_a∩E_b| ≪ J²Y/L + JY ≪ J²Y/L.

To apply it here, note that the CRT parameter interval has length O(Y), the determinant is O(X), and J≥C(log X)^(3/2). The small-prime divisor expansion can be cut at (log J)/4, while the average of the logarithmic tail of the actual inert-prime factor is O(1/log J + loglog X/J), just as in that analysis. Its worst weight is O(loglog X), so the mean determinant loss remains bounded. The isolated Δ=0 pairs supply the JY term.

Pick K=ceil(Y√L/J) distinct eligible primes. With C large enough this is possible by the prime number theorem, since the eligible population is ≍Y/L. The first moment is ≍KJY²/√L≍Y³. The second moment is O(KJY²/√L+K²J²Y/L)=O(Y³). Cauchy–Schwarz gives ≫Y³≍X targets.

This is a budget statement for the equal-pair construction. It does not require the arithmetic windows for the singleton and pair centers to have the same length, and does not assert that an arbitrary palette of the right cardinalities has the same coverage.
