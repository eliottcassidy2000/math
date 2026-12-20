# The two odd Gilbreath lags are not independent in the symmetric Markov proxy

Let S_i be stationary symmetric Markov signs with transition correlation ρ∈(−1,1). For an even window length n and N consecutive starts, define X as the sum of open-interior products over [j+1,j+n−1], and Y as the sum of full closed-window products over [j,j+n]. These are the two odd cumulative-sign lags. The two length-n sums have zero covariance with either X or Y by global sign reversal.

For the odd pair write c(h) for the covariance between one open-window product at j and one closed-window product at j+h. It is even in h and exactly

    c(h) = ρ^n       if |h|<n and h is even,
           ρ^|h|     otherwise.

Consequently Cov(X,Y)=Nρ^n+2Σ_(h=1..N−1)(N−h)c(h). This supplies the missing cross term in the [marginal variance formulas](https://github.com/eliottcassidy2000/math/blob/1ab34d5bfbdfebcf93de58d39b2fc0e48546a978/research/hardy-gilbreath-three-lag-exact-markov-variance.md).

## Why one odd/even distinction switches

Both products have zero mean. Cancel the overlap and order the remaining distinct sign positions. Pair consecutive selected positions; the expectation is ρ raised to the sum of the pair distances, since the Markov innovations on the disjoint pair intervals are independent. For h=0, only the two endpoints remain, distance n. For h=1 the remaining two positions are consecutive. For 2≤h<n the two surviving tails have lengths h−1 and h+1. If h is odd they are both even, so all pairs are adjacent and the total distance is h. If h is even they are both odd. One pair crosses from h−1 to n (distance n−h+1), and the adjacent pairs contribute h−1, giving total n. For h≥n the two entire odd blocks are disjoint, with one bridge of distance h−n+1 and adjacent pairs contributing n−1, total h. Reflection about the common unshifted midpoint proves c(−h)=c(h).

## Endpoint classes and finite calibration

In the [three-lag identity](https://github.com/eliottcassidy2000/abstract-structures/blob/aef354228f3c150fea25e8ffbe02a0e8216f9605/concepts/exact-vs-noisy-traces/gilbreath-endpoint-conditioned-three-lag-test-and-parity-cycle.md), the pooled signed sum of the open-interval product on agreeing endpoint windows is (X+Y)/2 and on opposite endpoint windows is (X−Y)/2. These equalities hold on any residue tape, since the indicator of endpoint agreement is (1+S_j S_(j+n))/2.

For n=524,288 and N=1,333,570, use the transition-fit ρ≈−0.12037904635 from the 30-million prime census and then symmetrize the proxy. The exact covariance formula gives Cov(X,Y)≈−325,788.56, a correlation of −0.237319. The agreeing and opposite sums therefore have proxy standard deviations 723.53 and 921.57 respectively, rather than the common 828.49 obtained by dropping covariance. The observed sums −1262 and 678 are −1.74 and +0.74 proxy standard deviations, respectively. This does not treat overlapping prime windows as independent, and is not a prime-process p-value.

As both n and N tend to infinity for fixed |ρ|<1, the covariance per start tends to 2ρ/(1−ρ²), since for each fixed h the even-lag contribution tends to zero and the odd-lag contribution is ρ^h. Geometric summability bounds the remaining terms, including the O(n|ρ|^n) even contribution. Combining Hardy's marginal formula gives limiting variance per start (1+ρ)/(2(1−ρ)) for the agreeing sum and (1−ρ)/(2(1+ρ)) for the opposite sum. A negative transition correlation therefore *reduces* the agreeing variance and *increases* the opposite variance, even though all three individual lag variances coincide in this limit.
