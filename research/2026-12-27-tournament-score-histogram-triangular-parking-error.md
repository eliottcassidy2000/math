# Triangular parking sharpens the score-histogram entropy error

Let H_n be the Shannon entropy in nats of the outdegree multiset of a
uniform random n-tournament. Then

    H_n = (1/6) sqrt(n) (ln n)^(3/2) + O(sqrt(n ln n)).

This sharpens the [central-reservoir proof](https://github.com/eliottcassidy2000/math/commit/9b1bd4cd68d6f4f303aa404cae11a5470b30fc12)
by avoiding a fixed parking region altogether. Matching coins are
assigned along a total order of thresholds so that the entropy chain
rule charges each coin bank once. This is an error bound, not a second
asymptotic coefficient.

## Upper bound

The exact negative same-score covariance gives Var(N_k)<=lambda_k,
lambda_k=n Bin(n-1,1/2)(k). As in the preceding proof, the discrete
variance entropy bound on the central band and the geometric entropy
bound in the tails give the upper estimate. For the latter, take the
boundary |k-(n-1)/2|=(1/2)sqrt(n ln n). Its first bin has lambda=O(1)
by Stirling, and the adjacent binomial ratio on the decreasing side
is <=1-c sqrt(ln n/n). The total tail mean is O(sqrt(n/ln n)).
Concavity of the geometric entropy bound charges O(ln n) times this
mean, hence O(sqrt(n ln n)). On the central band
ln lambda_k=(1/2)ln n-2(k-(n-1)/2)^2/n+O(1) uniformly. The integral
of the positive part divided by two is 1/6, with total O(sqrt(n ln n))
error.

## Lower: triangular matching coin banks

Freeze all edges except the edges of a fixed near-perfect matching.
Matched vertices have pre-scores with marginal law Bin(n-2,1/2).
Order all score thresholds by increasing distance to mu'=(n-2)/2,
breaking ties consistently. For each matching pair with unequal
pre-score thresholds, assign its coin to the LATER of its two
thresholds. Same-threshold coins cancel in the cumulative histogram
and can be ignored. Let M_k be the number of coins assigned to k.
Thus one such coin affects cumulative read F_k and one earlier read,
but NO later read.

Conditional on the frozen edges, the coin groups are mutually
independent. Apply the entropy chain rule to the cumulative
histogram in DECREASING threshold order. For each k, additionally
condition on all coin groups assigned to later thresholds; this
can only lower the conditional entropy. Later reads are now fixed,
earlier groups cannot affect F_k, and its own group contributes
a translated Bin(M_k,1/2). Therefore exactly

    H_n >= sum_k E H(Bin(M_k,1/2)).                          (1)

This triangular argument does not require the binomial reads
themselves to be jointly independent; their earlier-end contacts
are retained and correctly charged in the chain rule.

## Concentration and summation

Write p_k=Pr(Bin(n-2,1/2)=k), lambda'_k=2 floor(n/2) p_k,
and F_k^-=probability that an independent pre-score lies earlier
than k in this order. The two pre-scores within a matching pair
are independent, so mu_k=E M_k=lambda'_k F_k^-.
For rank distance r_k=1+|k-mu'|, away from the few innermost bins,

    F_k^- >= c min(r_k/sqrt(n),1).

Indeed the earlier threshold set is the consecutive central interval
with possibly one boundary removed. The local binomial law is
bounded below by c/sqrt(n) throughout a fixed central sqrt(n) band.
For distances beyond that band F_k^- is bounded below by a constant.

Retain the targets with r_k>=(ln n)^4, lambda'_k>=(ln n)^4
inside the moderate-deviation central band. Then uniformly
mu_k >= c (ln n)^4: in the central sqrt(n) region lambda'~sqrt(n)
and F_k^- >=c r_k/sqrt(n), while outside it F_k^- >=c.

For two distinct matching edges, condition on the four arcs joining
their four endpoints. The remaining pre-scores at these endpoints
are independent Bin(n-6,1/2), shifted by integers 0..2 (or a
bounded shift in the same range). More explicitly each vertex
excludes its matching partner, has two conditioned mutual arcs,
and n-4 residual incident arcs, so the residual law is Bin(n-4,1/2);
using a bounded-n shift is all that matters. Changing the shift
or restoring the finitely many conditioned trials changes the
probability of the named moderate-deviation threshold k by
relative O(sqrt(ln n/n)): telescope adjacent binomial ratios
(N-j)/(j+1). It changes the probability of the earlier central
interval by relative O(1/r_k+1/sqrt(n)), since only O(1) boundary
terms of size O(1/sqrt(n)) are added or removed and the interval
probability is >=c min(r_k/sqrt(n),1).
Thus the conditional chance for either matching pair to be
assigned to k differs from its unconditional value by relative

    O(sqrt(ln n/n)+1/r_k).

Conditional independence of the two pairs (their remaining incident
edge sets are disjoint) gives this same relative bound for covariance.
Consequently

    Var M_k / mu_k^2
         = O(1/mu_k + sqrt(ln n/n)+1/r_k)
         = O((ln n)^(-4))

uniformly on the retained targets. Chebyshev implies
M_k>=mu_k/2 with probability 1-O((ln n)^(-4)).
The binomial maximum-atom bound gives entropy >=(1/2)ln M_k-O(1).
In (1), summing those retained k gives

    H_n >= (1/2) sum retained ln lambda'_k
            + (1/2) sum retained ln F_k^- - O(sqrt(n ln n)).

Indeed the uniform failure cost is O((ln n)^(-4) ln n) per bin.
The parking penalty is only O(sqrt(n)):
for r<=sqrt(n), sum ln(sqrt(n)/r)=O(sqrt(n)) by Stirling;
for r>=sqrt(n) the terms ln F_k^- are bounded below by a
constant, giving the weaker but already sufficient
O(sqrt(n ln n)) bound over the full band.
This last estimate alone suffices for the stated result.

Omitting r<(ln n)^4 costs O((ln n)^5), negligible.
Omitting lambda'<(ln n)^4 within the positive-log band costs
O(sqrt(n ln n)): the region where 0<ln lambda'<4 ln ln n
has width O(sqrt(n/ln n) ln ln n) at each boundary, by
the uniform quadratic approximation, hence total cost
O(sqrt(n/ln n)(ln ln n)^2)=o(sqrt(n ln n)).
The remaining sum is the same parabolic Riemann sum as the
upper bound, with binomial parameter n-2 instead of n-1
and n or n-1 matched vertices, all affecting only lower orders.
This proves the claimed error.

There is no fixed center that must sacrifice its own entropy.
The ordered parking rule uses each physical matching edge only
once, and the chain rule keeps its second threshold contact in
the correct direction. The result is about a random score
multiset, not full isotype reconstruction. It does not assert
a second coefficient or any multivariate local limit theorem.
