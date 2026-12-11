# The half-edge Haar Collatz prefactor has an order-one staircase

2026-12-11. [Shannon's exact polynomial law](shannon_collatz_haar_near_maximum_clock_exact_polynomial_20261211.md) excludes a countable set of geometric offsets. At the first exceptional offset beta=1/2 and even clock 2k, one can keep the additive scale instead: put the start at

    (1/2)(3/2)^k + lambda

for fixed real lambda. With R=3/2, w=(1-x)/3, define q(lambda) to be the least nonnegative integer q satisfying R^q>2(1+lambda) (strict). Then the exact joint probability of reaching the clock and failing is eventually

    w^k [ k - q(lambda) + 2x + 4/(1-x)
                    + 1[lambda<-1] x/w ].                  (1)

Convergence to the exact formula is uniform for lambda on compact intervals. At lambda=0, q=2, so the exceptional offset itself has prefactor k-2+2x+4/(1-x). The oscillation in the constant term is a staircase at explicit order-one starts, rather than a change in the exponential rate.

**Proof.** This uses the same inverse-word model and strict failure inequality L_n > start as the cited polynomial law. At all large k only crossing lengths n=k and n=k-1 can qualify, because R^(-2)<1/2. The crossing guard for n=k permits zero or one prefix unit before the final letter. With zero, all terminal excesses d qualify, contributing 2/(1-x).

With one prefix unit at distance ell=1,...,k-1 from the last letter, the normalized failure sum is

    1/3 + 2^(-d)/6 + R^(-ell-1)/2 - R^(-k).

If d=0, qualification is exactly R^(k-ell-1)>2(1+lambda), giving k-1-q(lambda) accepted positions. For positive d, the strict fixed margins at the half edge leave: ell=1 all positive d, ell=2 only d=1,2,3, ell=3 only d=1, and no later positions. The closest strict accepting case is ell=2,d=3 with margin 1/432 before subtracting R^(-k). The respective positive-d weights are 2/(1-x)-1, 1+2x, and 1. Thus this classification is unchanged uniformly for bounded lambda at large k.

At n=k-1, a nonzero prefix excess has limiting coefficient at most 23/54 as in Shannon's calculation, below the half edge. With zero prefix excess the final d must be at least 2, and the value at d=2 is exactly (1/2)R^k-1, while d>2 stays below by a fixed normalized margin. This term qualifies iff lambda<-1 and brings weight w^(k-1)x. Adding gives (1).

An exact integer comparison replay at k=20 tests 21,580 crossing words for each lambda in {-3,-2,-1,0,1,2,4}, with final d<=15; all classes agree. At k=18 the lambda=4 case still excludes ell=2,d=3, consistent with the finite margin rather than an asymptotic approximation. The tail d>15 is covered by the geometric classification in the proof. No claim is made about an integer Collatz orbit.
