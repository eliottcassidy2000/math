# Uniform opposite-star interval states have an exact joint staircase clock

The [shifted-staircase interval](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) has 2^m states for m=n−1. Sample a uniform **state**, not a time on a uniform shortest path. If R is the number of bridge replacements already completed and D is the distance to the initial star, then
```
E[u^R q^D] = 2^(−m) ∏_(j=1)^m (1+u q^j).
```
The shifted ideal has a strict sequence of nonzero row lengths, each at most m. Conversely any subset of {1,…,m} supplies those row lengths, sorted decreasingly, and forms exactly one ideal. Thus a uniform ideal chooses each possible length independently with probability 1/2. Every nonempty row contains exactly one diagonal replacement, while all its other cells count crossings, giving R as the number of chosen lengths and D as their sum. In particular the number of states at midpoint layers is not a count of shortest paths through those layers.

This gives the exact moments
```
E R=m/2,       Var R=m/4,
E D=m(m+1)/4,  Var D=m(m+1)(2m+1)/24,
Cov(R,D)=m(m+1)/8.
```
The correlation tends to sqrt(3)/2. After separate centering and variance scaling, (R,D) converges jointly to a Gaussian pair with that correlation: in every fixed linear projection the largest normalized coefficient of the underlying independent Bernoulli variables is O(m^−1/2), so the Lindeberg criterion holds. Conditioning on R=r picks a uniform r-subset; in that slice E[D|R=r]=r(m+1)/2 and Var(D|R=r)=r(m−r)(m+1)/12, by sampling without replacement. The remaining variance is the precise loss from keeping replacements but forgetting crossings.

There is also an exact finite comparison to a square board. With marks fixed at r, subtract the baseline staircase (1,…,r) from the selected increasing lengths. Then D−r(r+1)/2 is the area of an ordinary Ferrers diagram inside an r by (m−r) rectangle. Its conditional generating function is the Gaussian binomial [m choose r]_q divided by binom(m,r). This recovers the shifted-to-ordinary diagram conversion on the actual named interval, without claiming a uniform shortest-path measure. These are abstract ledger states, not prime adjacency.