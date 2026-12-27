# Sharp Shannon constant for the sorted tournament score histogram

Let T be a uniformly random labeled tournament on n vertices and
N_k the number of vertices of outdegree k. The sorted score sequence
and the histogram (N_0,...,N_(n-1)) contain exactly the same information.
In natural entropy units,

    H((N_k)) = (1/6+o(1)) sqrt(n) (ln n)^(3/2).

In bits the constant with natural logarithms in the scale is
1/(6 ln 2). Equivalently with log_2 n in the scale the constant is
sqrt(ln 2)/6. This sharpens the [matching lower bound and entropy order](https://github.com/eliottcassidy2000/each-problem/commit/95d1fd57b6a43fd58ec432a34f6c082eeb3ef480).
The mechanism is a **central reservoir of thresholds**: reserve
a vanishing fraction of the moderate-deviation band as the other
ends of independent physical matching coins.

## Upper bound

Let lambda_k=n Pr(Bin(n-1,1/2)=k). For distinct vertices their degree
indicators at the same threshold k have nonpositive covariance:
condition on their common edge and write u=Pr(Bin(n-2,1/2)=k),
v=Pr(Bin(n-2,1/2)=k-1). The joint probability is uv, marginal
(u+v)/2, giving covariance -(u-v)^2/4. Hence Var(N_k)<=lambda_k.

For an integer random variable Y, adding an independent uniform
[-1/2,1/2] variable and using the Gaussian maximum-entropy bound gives
H(Y)<=1/2 ln(2 pi e (Var(Y)+1/12)). For nonnegative integer Y with
mean lambda, the geometric maximum-entropy bound is
H(Y)<=(1+lambda)ln(1+lambda)-lambda ln lambda.

Put mu=(n-1)/2. Uniformly for |x|=|k-mu|<=C sqrt(n ln n),
Stirling expansion gives

    ln lambda_k = (1/2)ln n - 2x^2/n + O(1).

Fix any delta>0 and restrict to |x|<=(1/2+delta)sqrt(n ln n).
The entropy subadditivity and variance bound there give

    H(histogram on band) <= (1/2) sum [ln lambda_k]_+
                           +O(sqrt(n ln n)).

The sum over the positive part is a Riemann sum. With
z=x/sqrt(n ln n), the leading integral is

    sqrt(n)(ln n)^(3/2) * integral_{-1/2}^{1/2}(1/4-z^2) dz
      = (1/6) sqrt(n)(ln n)^(3/2).

Outside the band the total expected occupancy is
O(n^(1-2(1/2+delta)^2)) by the elementary binomial Chernoff bound.
Using the geometric entropy bound and concavity across at most n
bins, the total tail entropy is O(n^(1/2-2delta-2delta^2) ln n),
negligible compared with the leading scale. This proves the upper
constant.

## Lower bound: one independent contact per tail threshold

Freeze every edge except the edges of a fixed physical matching on
2 floor(n/2) vertices. The frozen pre-score of a matched vertex
is its number of wins on the n-2 other incident edges. A matching
edge coin changes the cumulative histogram

    F_k = number of vertices with final score <= k

only at its two endpoint pre-score thresholds. At an endpoint whose
pre-score is k, the coin contributes either zero or one to F_k.
The other endpoint gets the opposite coin. We will retain almost
all tail thresholds while using a small central reservoir for the
second endpoint, so that independent crossing loads pay almost the
full marginal entropy constant.

Let mu'=(n-2)/2, take the central reservoir
R={k: |k-mu'|<=sqrt(n) ln ln n}, and take target thresholds

    J={k not in R: |k-mu'|<=(1/2-delta)sqrt(n ln n)}

for fixed small delta>0. The reservoir has o(sqrt(n ln n)) bins but
its pre-score probability tends to one: write
tau=Pr(Bin(n-2,1/2) not in R)=o(1) by Chernoff.
Let lambda'_k=2 floor(n/2) Pr(Bin(n-2,1/2)=k).
Uniformly on J, lambda'_k>=n^(2delta-2delta^2+o(1)) tends to infinity.

For each frozen edge configuration let L_k count matched vertices
with pre-score k, and B_k count such vertices whose matching partner
has pre-score outside R. We claim

    P(L_k-B_k >= lambda'_k/2)=1-o(1)

uniformly on J. The proof uses physical coin independence, not
independent vertex scores: within one matching pair, the two
pre-scores are independent (their common edge is excluded), while
for vertices in different pairs, conditioning on their one shared
frozen edge yields the same negative covariance calculation as above
with Bin(n-3,1/2) remaining degrees. Thus Var(L_k)<=lambda'_k,
and Chebyshev gives P(L_k<3lambda'_k/4)=O(1/lambda'_k).
Independence of pre-scores within a pair gives E B_k=lambda'_k tau;
Markov gives P(B_k>lambda'_k/4)<=4tau. This proves the claimed bound.

After freezing, reveal all matching coins EXCEPT those with one
endpoint threshold in J and the other in R. This selection depends
only on frozen edges. A retained coin affects exactly one target
cumulative count F_k, and each is still an independent fair coin.
The conditional joint law of (F_k)_(k in J) is therefore a product
of shifted Bin(c_k,1/2) laws, c_k=L_k-B_k. A sign reversal of a coin
only changes the shift. Hence

    H(histogram) >= E sum_{k in J} H(Bin(c_k,1/2)).

The binomial entropy is at least (1/2)ln c-O(1) for c>=1 by the
maximum atom bound C/sqrt(c) (Stirling). With the uniform probability
estimate just proved, this lower bounds the histogram entropy by

    (1-o(1)) * (1/2) sum_{k in J} ln lambda'_k - O(|J|).

The reservoir removes only o(sqrt(n ln n)) thresholds, each contributing
O(ln n), hence negligible leading mass. Another Stirling/Riemann sum
shows the liminf coefficient is at least

    integral_{-(1/2-delta)}^{1/2-delta}(1/4-z^2) dz.

Let delta decrease to zero, obtaining 1/6 and matching the upper bound.

The two-endpoint structure of each matching coin is essential: freezing
all edges independently at each score bin is not possible. Choosing a
central reservoir uses almost all pre-score probability while sacrificing
only a vanishing fraction of the number of moderate-deviation bins.
Thus marginal entropies add at leading order despite long-range
histogram dependencies, without a growing-dimensional multivariate CLT.

This is a statement about Shannon entropy of score information in a
random labeled tournament (equivalently the random score multiset).
It is not a statement that scores determine isotype, nor that every
histogram having those typical counts has equal probability. For
comparison the [score-functional CLT](https://github.com/eliottcassidy2000/math/blob/a91ab01aaf30aa1bc472d7a9cb862f3c83d3c4ff/research/nemenyi-crypto051-tournament-empirical-score-functional-clt.md)
retains finitely many test functions; this proof handles the growing
moderate-deviation band directly.
