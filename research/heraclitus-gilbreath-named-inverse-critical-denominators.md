# Close denominators change the named CRT inverse window

In [the exact named inverse](https://github.com/eliottcassidy2000/math/blob/3d284ec7fa26259acce3b03319a7de5b7833d0bb/research/heraclitus-gilbreath-pooled-wheel-inverse-condition-number.md), the sharp TV norm is (L_M+L_(M−1))/2, where L_j=E[(2exp(T)−1)^j] and T initially sums independent exponentials of means 1/n_p. Let P_M=∏(1−M/n_p) and tilt the law by exp(MT), so T now sums independent exponentials of rates g_p=n_p−M. Combining the two summands *before* approximating gives the exact formula
```
P_M A_M/2^(M−1) = E_tilt[(1−exp(−T)/2)^(M−1)].
```
The equality follows from (2e^T−1)^M+(2e^T−1)^(M−1)=2e^T(2e^T−1)^(M−1).

**First correction in the separated regime.** In [Neményi's window](https://github.com/eliottcassidy2000/abstract-structures/blob/587c03c71983f15719a0dcdeec5b39bf73cb87a3/abstract-concepts/gilbreath-named-inverse-gumbel-amplification.md), assume all g_p≥δM, µ=Σ 1/g_p=log M+O(1). Set x=M exp(−µ)/2 and V=Σ 1/g_p². The exact formula improves to
```
P_M A_M/2^(M−1)
 = e^(−x) [1+(x−x²/2)/M+(x²−x)V/2] + O(M^−2).
```
Put f(u)=(1−exp(−u)/2)^(M−1). Its first four derivatives are uniformly bounded for u≥0, by writing each term as a bounded sum of powers of M exp(−u)/2 times its exponential decay (small M can be treated separately). At µ, expand f(µ)=e^(−x)[1+(x−x²/2)/M+O(M^−2)] and f''(µ)=e^(−x)(x²−x)+O(M^−1). The tilted variance is V=O(M^−1); distinct denominators give third centered moment 2Σ g_p^−3=O(M^−2) and fourth 3V²+6Σ g_p^−4=O(M^−2). Taylor to cubic order gives the stated correction.

**Boundary regime.** Keep a fixed list of gaps g_j>0 and send all other gaps beyond G→∞. Write µ_far=Σ_far 1/g_p and suppose µ_far−log M→c. Then the normalized amplification tends to E[exp(−exp(−c−Y)/2)] with Y an independent sum of exponentials of rates g_j. More quantitatively substitute the finite c_M=µ_far−log M; the error is O(M^−1+(G−1)^−1) for bounded c_M. Conditional on Y, replace the far sum by its mean at cost O(Σ_far g_p^−2) via the bounded second derivative; approximate the remaining power uniformly since Y≥0. A single close gap g=1 gives (1−e^−x)/x with x=e^−c/2, since exp(−Exp(1)) is uniform. At c=0 this is 0.786939; putting the mean of the near term into the exponential would give 0.831986. Thus the boundary remembers the distribution of the close waits, not only their average.

These results concern random after-span phase laws and do not assert that particular close-denominator configurations occur on prime boards.
