# A fixed carry row has a prime-base noise law and a sharp most-noisy pattern

Combine the [odd-base Pascal ledger](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md) with the [binary within-row clock](https://github.com/eliottcassidy2000/math/blob/5a85a7aaee3471f362410260c5403a6082a8ccfb/research/erdos-gilbreath-carry-clock-quenched-row-variance.md). For a fixed base q≥2, take a k-digit row M, choose J uniformly on 0,…,M, and count carries in J+(M−J). A typical row has within-row Gaussian variance scale

    (q+1)k / [6(q−1)].

The row center is k−s_q(M)/(q−1), where s_q is the digit sum. Sampling rows with weight M+1 adds independent Gaussian center fluctuations of variance (q+1)k/[12(q−1)]. This works for composite bases as a carry result; the Pascal valuation interpretation needs prime q.

There is also a sharp maximum among nonvanishing-height row sequences (M+1≥q^k/k). The maximal limiting variance per digit is **(q+1)/[4(q−1)]** for odd q, reached by repeating the middle digit (q−1)/2. For q=2 it is **2/3**, not 3/4, reached by alternating digits. Moreover a binary row sequence attains 2/3 asymptotically iff its fraction of adjacent repeated digits tends to zero.

## Law in a typical row

Before conditioning on J≤M, the borrow c_i of subtracting a uniform k-digit J obeys

    E[c_(i+1)|c_i]=(q−1−m_i+c_i)/q,

where m_i is digit i of M. Thus the borrow probability p_i ranges uniformly over the q^i-point grid when the row is uniform, and Cov(c_i,c_j)=q^(−(j−i))p_i(1−p_i). Its sum has variance ((q+1)/(q−1))Σ p_i(1−p_i)+O_q(1); the mean differs from the proposed row center by a bounded term. The same contraction shows that the empirical average of p_i(1−p_i) tends in probability to 1/6 over rows. The bounded martingale decomposition and predictable-variance concentration in the binary proof work with 1/q in place of 1/2. Conditioning on no final borrow changes the prefix ending L digits before the end in TV by O(q^−L q^k/(M+1)); take L of order log k. The last L carries do not affect the Gaussian limit. For the variance on nonvanishing-height rows this approximation also gives o(k) error: take the TV error o(k^−2) and bound the contribution of the last L terms by O(L√k+L²). Center fluctuations follow by the ordinary digit-sum CLT (the weight M+1 can be approximated using only the highest O(log k) digits). The conditional fluctuation law tends to a constant law in probability over rows, giving the independence.

## Sharp variance and binary stability

The universal bound p_i(1−p_i)≤1/4 is attained in the limit for odd q by the middle-digit row, for which p_i tends geometrically to 1/2.

For q=2 put y_i=p_i−1/2. Then 2y_(i+1)−y_i is exactly ±1/2. The exact identity

    (2u−v)² = 6u²+3v²−2(u+v)²

gives

    Σ_(i=1)^k y_i² = k/36 + (2/9) Σ_(i=0)^(k−1)(y_(i+1)+y_i)² + O(1).

Thus the average p_i(1−p_i) is ≤2/9+O(1/k), giving 2/3 for the borrow variance. Alternating input digits force p_i to approach the 1/3,2/3 cycle and attain it. For stability write e_i=y_(i+1)+y_i and s_i=4y_(i+1)−2y_i=±1. Then e_(i+1)=e_i/2+(s_i+s_(i+1))/4, so if the adjacent digits differ the error halves. A repeated digit instead forces |2e_(i+1)−e_i|=1, after multiplying that recurrence by 2. Each repeat therefore contributes at least 1/5 to e_i²+e_(i+1)², and no e_i is charged more than twice. Conversely the recurrence and the summable geometric kernel give Σe_i²=O(1+# repeats). The variance deficit is consequently comparable to the repeat count, up to O(1) in free-row variance and o(k) when the endpoint is imposed. This is a property of the source register, not a distributional assumption on prime gaps.
