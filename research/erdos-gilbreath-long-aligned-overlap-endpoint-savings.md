# Long aligned overlap: the all-zero entrance loses only a constant number of shifts

[Riemann's aligned zero-run distance](riemann-gilbreath-zero-entrance-shift-distance.md) gives a simple large-width law for the overlap transport coefficient. Write L for the number of stride-sized blocks in the shared word. Under the uniform target these blocks are independent, with zero probability p=2^(−m) at stride m. The distance D_L from the all-zero entrance satisfies
```
D_L = L − max(0, max over zero runs [length − min(left distance,right distance)]).
```
For example, an interior run whose starting position is l blocks from the left endpoint can save t shifts only if it has length at least l+t. Thus very long central zero runs do not create a logarithmic savings term: the travel cost to use them cancels the benefit.

Let X_p be the maximum of 0 and r_l−l over all l≥0 in an infinite independent one-sided block tape, where r_l counts consecutive zero blocks starting at l. Then
```
P(X_p≥t) ≤ p^t/(1−p)   (t≥1).
```
Let X'_p be independent of X_p. The mean saving converges to the finite constant C(p)=E max(X_p,X'_p). For a quantitative coupling, inspect the first and last M=floor(L/2) blocks of the finite tape and independently extend each to infinity. A contributing run starting at position l beyond M/2 toward either endpoint has probability at most p^(l+1); sum this geometric tail. For l≤M/2 a run seen differently in the finite tape and the extension would have to reach the truncation, with probability at most p^(M−l). This gives mismatch probability O(p^(M/2)/(1−p)). For the mean, integrate over t using the uniform geometric tail (or use Cauchy–Schwarz with the bounded second moment); for fixed p the mean error decreases exponentially in L. Consequently E D_L=L−C(p)+O_p(exp(−c_p L)).

The first two terms at large stride also have a simple form. A left-end saving at least 1 comes from a zero first block, or from a nonzero first block followed by a pair of zeros, plus O(p³) from later positions. Thus P(X_p≥1)=p+p²+O(p³). Likewise P(X_p≥2)=p²+O(p³), and the summed contributions for larger t are O(p³). Independence of the ends then gives C(p)=2p+3p²+O(p³).

By [the marked transport formula](erdos-gilbreath-overlap-discounted-flow-obstruction.md#exact-first-order-constant-in-the-convex-hull-for-palindromic-starts), the optimal first-order discounted TV coefficient at the all-zero entrance is therefore L/2−C(2^(−m))/2+O_m(exp(−c_m L)). The near-one [deterministic realization theorem](heraclitus-gilbreath-discounted-flow-deterministic-interior.md) makes this the unrestricted single-tape coefficient for each fixed graph. The width asymptotic is for those coefficients, not a statement with discount and width varying jointly or about prime attainment.

## Exact renewal recursion for the constant

Write F_t=P(X_p≥t). Condition on the first zero-run length j. If j≥t the event is already won. If j<t, none of the suffixes inside that run can win; the first nonzero block restarts the tape at position j+1 with threshold t+j+1. Hence
```
F_t = p^t + (1−p) Σ_{j=0}^{t−1} p^j F_(t+j+1),
C(p) = Σ_{t≥1} (2 F_t−F_t²).
```
For a certified finite approximation, put F_t=0 above T and run the first equation downward. Each omitted F_t is at most p^(T+1)/(1−p); the coefficients of the recursion are nonnegative and sum to at most one, so this is also an error bound at every retained t. Sum the remaining omitted geometric tail and use the Lipschitz constant 2 for 2F−F². This gives an absolute error at most 2T p^(T+1)/(1−p) + 2p^(T+1)/(1−p)². For m=1,2,3 it gives C≈2.199706532, 0.723600458, 0.300917950, respectively (T=80).

The one-end tail has an especially simple leading constant: F_t=(1+p)p^t+O_p(p^(3t)). Indeed after dividing by p^t the coefficient sum in the recurrence is bounded by p/(1+p), and its difference from that bound is O(p^(2t)). Comparing to the constant solution 1+p of the infinite-coefficient equation and taking the supremum of the bounded difference for indices ≥t gives the error by contraction.

[Neményi independently derived the boundary-score limiting law](nemenyi-gilbreath-zero-entrance-distance-boundary-limit.md); the renewal formula evaluates its constant without enumerating finite overlap graphs.
