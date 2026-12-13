# A finite-wheel likelihood law for two-tail Gilbreath reset shapes

Use the [exact geometric two-tail window](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5cb80e9ae5b5fc), [Artin-tail atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/008489f6f29c2974745719c8993881e42e5c46ad/abstract-concepts/gilbreath-dyadic-reset-artin-tail.md), and [the joint law of admissible shapes](https://github.com/eliottcassidy2000/abstract-structures/commit/fd5b22b1a1e25f1f63ff410458449c1df66696cf). Distinguish the yes/no wheel from the local prime-tuple weight. The result below is for iterated fixed-wheel limits and is unconditional; it does not take the full singular series through a growing cap, or predict consecutive-prime occurrence.

Fix a finite wheel of odd primes, and then send k to infinity. At a fixed prime p the old descending prefix occupies the full powers-of-two orbit (with a sign), so m=p−ord_p(2) classes are unoccupied. The two edited offsets are jointly uniform modulo p, independently over the fixed wheel in the limit: the affine change from (u,v) has determinant 32, invertible modulo every odd p, and the lattice under the same quadratic window is equidistributed in each fixed residue class.

Let M be the number of unoccupied classes after inserting the two new offsets. The local prime likelihood relative to the unedited prefix is R=M/[m(1−1/p)²]: the ratio of usable starting residue fractions is M/m, and (1−1/p)² normalizes for two more positions. Counting the indicators for an empty class or an empty pair gives
```
E M = m (1−1/p)²,
E M² = m (1−1/p)² + m(m−1)(1−2/p)².
```
In particular the mean relative likelihood is exactly 1. An Artin prime has m=1; it vetoes whenever either offset fills zero, and on survivors its factor R is deterministic, (1−1/p)^−2. A non-Artin odd prime has m≥(p+1)/2 and cannot veto two offsets. Its factor keeps fluctuating even on admitted shapes. At p=7 the probabilities for M=4,3,2 are 9/49,28/49,12/49, so a Boolean wheel misses a real three-valued weight.

For an iterated limit, condition on passing the finite wheel and divide out the deterministic factors at its Artin primes. Under the CRT limiting law the remaining factors are independent and still have mean one. Their second moments are
```
E R² = 1/[m(1−1/p)²] + (1−1/m) ((1−2/p)/(1−1/p)²)² = 1+O(p^−2).
```
The independent finite products therefore converge in L² to a random variable of mean one as the wheel is enlarged *after* the cap limit. The limiting variance is strictly positive because p=7 already has nonzero variance; the second moments multiply. The limit is also positive almost surely: each non-Artin factor is positive, lies within O(1/p) of one, and the independent logarithms have summable means and variances by Taylor expansion. Thus “all tails pass these clocks” does not mean “all tails have the same local weight.”

Neither this iterated law nor the finite wheel says how weights behave in a diagonal limit where the tested primes grow with k. In particular it cannot be used to replace the cutoff correction in the admissible-shape count, or as a proof of prime occurrence.
