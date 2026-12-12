# Exact cross-rank covariances read the direction of the live-prime clock

In the [limiting live-prime process](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c), let R_k(t) be the kth smallest position at log-log-log time t. Each marginal is Gamma(k,b). Put theta=e^-t and let L_k be the index of the kth success in independent Bernoulli(theta) trials.

For all l,k>=1 and t>=0 the exact directed covariance is
\[
 \operatorname{Cov}(R_l(0),R_k(t))
 = \theta b^2\mathbb E\min(l,L_k)
 = \theta b^2\sum_{j=0}^{l-1}
                 \Pr(\operatorname{Bin}(j,\theta)<k).
\]
Indeed when the initial Poisson points are ordered, each survives independently with probability theta, so R_k(t)=theta R_(L_k)(0) and L_k is independent of all initial positions. Initial spacings are independent exponentials of mean b, making Cov(R_l(0),R_i(0))=b^2 min(l,i).

If l<=k the covariance is simply theta b^2 l. If l>k and t>0, it is strictly larger than theta b^2 k: interchanging the observation ranks changes the answer. For the first two ranks the discrepancy is
\[
 \operatorname{Cov}(R_2(0),R_1(t))
 -\operatorname{Cov}(R_1(0),R_2(t))
 =b^2\theta(1-\theta).
\]
The asymmetry peaks at t=log 2. For a general fixed k<l, the ratio of these two directed covariances tends to l/k for long lags, although both covariances vanish. Thus one can read the direction of time from bounded-variance order statistics; one does not need the infinite-mean harmonic mass.

## Reverse dynamics on the first k ports

The [reverse marked birth construction](https://github.com/eliottcassidy2000/math/commit/66357115e2d16da4613bb5eea365f692885331a0) gives a closed finite-state-coordinate rule for the whole first-k vector, without an unseen reservoir. In reverse, every position expands at rate one. A birth enters below the kth position at rate R_k/b, uniformly in (0,R_k), and the previous kth position drops from the vector. Births above the kth do not matter then or later: the expansion is common and insertions only lower the ranked cutoff relative to that expansion. Thus the reverse generator at 0<x_1<...<x_k is
\[
\mathcal L_{\rm rev}f(x)=\sum_i x_i\,\partial_i f(x)
 +\frac1b\int_0^{x_k}
     \bigl[f(\operatorname{first}_k(x\cup\{y\}))-f(x)\bigr]\,dy.
\]
For the forward first-k vector the corresponding rule is contraction, death of each of its k sites at rate one, and a fresh exponential gap above the current last position when replacing the dead site. The covariance calculation does not assume these two generators are identical. Their different data flows account for the lag asymmetry.
