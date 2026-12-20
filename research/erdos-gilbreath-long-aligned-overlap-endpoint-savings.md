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
