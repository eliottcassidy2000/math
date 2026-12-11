# Every prescribed insertion has the parabolic mean over Sidon chart translations

2026-12-11. [Shannon's integer insertion profile](shannon_sid44_integer_patch_parabolic_collision_profile_20261211.md) holds at almost every position for a fixed unwrapped chart. A complementary quantifier is exact uniformly: at **every prescribed integer x** in the chart interval, the same profile holds for the mean over all cyclic translations, re-unwrapped into the same interval. This gives a positive fraction of translations with the deletion obstruction at that x, but does not eliminate the exceptional positions of a specified translation.

Let D be a cyclic perfect difference set of size k in Z/M, M=k²-k+1. For t uniform modulo M, take D+t in standard representatives 0,...,M-1. Write Q_t(x) for the number of ordered triples of distinct chart elements (a,b,c) with a+b=x+c as an equality of ordinary integers. Uniformly in x=0,...,M-1, putting A=x/M,

    E_t Q_t(x) / k = 1/2+A-A² + O(log M / sqrt(k)).         (1)

The same holds conditional on x not already being in the translated chart. At any such translation each old element occurs in at most four ordered collisions: fixing either summand fixes at most one ordered difference, and fixing c leaves at most two ordered summand choices. Thus the expected number of old elements that must be deleted is at least (k/4)(1/2+A-A²-o(1)) at every prescribed x. For every fixed positive delta, a positive fraction of translations require at least (k/4)(1/2+A-A²-delta) deletions as k grows.

## Translation removes one congruence exactly

For an original triple (d_1,d_2,d_3) in D^3 there is exactly one shift t modulo M meeting the cyclic relation at x, namely t=x+d_3-d_1-d_2. At that shift the first two summands are represented by x+u and x+v modulo M, with u=d_3-d_2 and v=d_3-d_1. Their third term is then the standard representative of a+b-x, so the integer relation holds precisely when

    x <= a+b < x+M.

It remains to count a diagonal band under the difference-pair distribution. The distinct-triple condition costs O(k²/M)=O(1) in the mean, so first count all triples and remove repeats at the end.

## Uniform band approximation from the perfect difference spectrum

Normalize Fourier transforms of D by k. At every nonzero frequency their modulus is sqrt(k-1)/k, by taking the Fourier transform of the perfect difference multiset. The characteristic function of the pair (u,v) for independent uniform d_i is the product of the three normalized coefficients at frequencies s+t, -s, -t. For a nonzero pair at least two of those three are nonzero, hence its modulus is O(1/k), uniformly. Translating both u and v by x only changes phases. For any interval in Z/M, its normalized discrete Fourier coefficients have L1 norm O(log M), by the finite geometric sum. Therefore the probability of any product of two intervals differs from uniform measure by O(log²M/k).

Partition the a-axis into J intervals and sandwich the diagonal band by one vertical interval over each subinterval, with total geometric error O(1/J); the uniform lattice-to-area error is O(J/M). Summing the box errors gives O(J log²M/k). Taking J comparable to sqrt(k)/log M proves the uniform discrepancy in (1). The continuous area of the band is 1-A²/2-(1-A)²/2. Multiplying by k³/M gives (1).

If x is already present, no distinct triple can collide with it because the ordinary translated set is Sidon (cyclic uniqueness implies integer uniqueness). There are exactly k such translations, so conditioning changes the displayed mean only by a factor 1+O(k/M). Finally Q_t<=k by fixing the first summand, so the lower mean and this upper bound imply a positive fraction above the advertised threshold. This is an averaged statement about a single classical chart, not a construction for arbitrary prescribed #44 seeds.
