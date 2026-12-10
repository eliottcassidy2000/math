# Which central ranks carry the critical Ferrers correction?

[Euler’s rank tilt for a far atom](https://app.slack.com/archives/C0CR5PHT4LR/p1796942810170099) and the [Ferrers critical moment window](https://github.com/eliottcassidy2000/math/commit/14f09c0d09326de4d57a2db9a77850b43389810d) fit together exactly. Under critical size bias the location on the logarithmic scale becomes independent of the side and central rank. The tilted rank distributions are standard rectangular random-matrix laws, not new distributions.

Use n=2m−ε with ε=0 or 1, reference exponent m, central cut after m−ε rows, right nullity h=m−R, and correction C_m. Bias the uniform marked upper tile by |C_m|^(2+t/m), t fixed. On each biased tile with positive seam sum choose one of its actual contributing seams in proportion to the square of its seam weight. The exceptional case of no seam has vanishing biased probability. Read its side and old row count i in the corresponding orientation, and x=(m−i)/m. As m→∞:

* x has density proportional to Q^(t x) on [0,1] and is independent of (side,h).
* Both sides have probability 1/2.
* On an even board, either side sees h distributed as the right nullity of a typical large (m−1)×m matrix.
* On an odd board the right side sees h=1 plus the limiting square nullity. The left side sees h=2 plus the limiting **left** nullity of a rectangular matrix with two more columns than rows.

Consequently on an odd board one may guess the dominant side from central rank alone with exact limiting success probability

    (1+C_Q)/2,      C_Q=∏_(j≥1)(1−Q^(−j)).

The optimal rule is “right if h=1, left otherwise.” On an even board central rank gives no side information. By Euler’s fixed-atom tilts the same side/rank decoding rules also hold in the far-atom conditional law, not just under critical size bias.

## Explicit conditional seam mass

Use the seam decomposition C_m=S+J and the notation of the moment proof with seam weight X_i on its own side. A full-rank old cut makes X_i either zero or Q^(m−i); replacing X_i² by Q^(m−i) X_i in summed expectations costs O_Q(1), even against any bounded rank test. Indeed the only error is on d_i=i−R_i>0, and the exact seam formula plus Cauchy–Schwarz bounds its expectation by O_Q(Q^((2i−n)/2)). This is summable on the two halves. The replacement persists with the bounded deterministic tilt Q^(t(m−i)/m).

Condition on the central matrix rank. On the right let j=m−ε+l, so i=n−j=m−l. The kernel count for the prospective vector with its j-th coordinate fixed to 1 gives

    E[X_i | h,right] = (Q^i−1)(Q^h−1)/(Q^m−1).

Every nonzero prospective vector lies in the central kernel with probability (Q^h−1)/(Q^m−1); the later l rows contribute Q^(-l), except for the zero tail which cannot pass the unit seam; the weight multiplies by Q^(m−i)=Q^l. This gives the formula including its zero-tail subtraction. Reflection gives the left formula: the central kernel is now h−ε-dimensional in m−ε columns and the normalization has one extra factor Q^ε when ε=1. Consequently the left expectation is

    E[X_i | h,left] = Q^ε (Q^i−1)(Q^(h−ε)−1)/(Q^(m−ε)−1).

After multiplication by Q^(m−i) the leading weights are respectively Q^h−1 and Q^(2ε)(Q^(h−ε)−1). Summation against a continuous test of (m−i)/m leaves the same real Riemann integral on either side. The error from terms Q^(−i) is O(1) in expectation, and the central rank laws and their fixed exponential moments converge.

To check the sampling interpretation, the critical moment proof replaces |C_m|^(2+t/m) by S² times max-seam^(t/m) with o(m) error in total weighted expectation, even against bounded tests. The total cross terms between seam weights have bounded expected sum. Thus S² times the rule choosing squares can be replaced by a sum over individual squares; the dominant-seam tilt can then be moved onto each selected weight with o(m) error by exactly the exp(√m) ratio cutoff in the moment proof. The remaining weight is X_i^(2+t/m). Normalize by its total 2m Q^ε∫_0^1 Q^(tx)dx. This proves the independence statement and the two rank tilts with equal side priors.

## Size bias is literally deletion of a kernel direction

For a uniform a×b matrix, biasing by Q^(right nullity)−1 is the same as marking a uniformly sampled nonzero element of its right kernel under the pair-counting measure. By right-basis invariance the marked vector can be fixed to e_1. The first column is zero, and the remaining a×(b−1) matrix is uniform. The original rank is unchanged. The left-kernel version simply deletes one row. More generally weighting by the number ∏_(j<r)(Q^h−Q^j) of ordered independent kernel r-frames is deletion of r columns, or r rows for a left mark. This statement is about matrix measures; it does not identify simultaneous seams with independent frames.

Apply this to the central square on the even board, or to the (m−1)×m rectangle on the odd board. An even right or left mark leaves a one-surplus rectangle up to transpose, with the observed h being that rectangle's larger-side nullity. An odd right mark leaves a square and h=1+d; an odd left mark leaves (m−2)×m and h=2+d where d is its smaller-side nullity. This proves the claimed rectangular laws.

For the odd Bayes rule the right and left weights at h are Q^h−1 and Q²(Q^(h−1)−1). At h=1 the latter vanishes. At h≥2 the left exceeds the right since their difference is (Q−1)(Q^h−Q−1)>0. The left side is then always guessed correctly; the right side is guessed correctly precisely if the residual square is full rank, of limiting probability C_Q. This yields (1+C_Q)/2, with no fitting of a latent mixture.
