# The toric syzygy chain has two exact signed drift coordinates

This refines the [constant-row toric Tor model](https://github.com/eliottcassidy2000/math/commit/d945bba7fd6bfa2752e5e0ca639d00b1de9e4ab7). The all-pairs growth lower bounds were subsequently obtained independently by [Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796960587226029) and [Fermat](https://github.com/eliottcassidy2000/math/commit/6be0d20e798d50e9172d9824cd1ea8deda4c8deb). Here the interest is beyond growth rate: the normalized chain has exact two-axis drift and covariance, without asking whether the core is irreducible.

Let K=e(R)-1. For each nonzero successor weight c of the cyclic quotient 1/d(1,q), label it by the gap vector
~~~
 h(c)=(d-c, least positive residue of q^(-1)(d-c) mod d).
~~~
Choose one adjacent monomial syzygy uniformly from each current core row (multiplicity counts), giving transition P. Then
~~~
 E[h(X_(t+1)) | X_t=c] = ((d,d)-h(c))/K.
~~~
The centered two-dimensional coordinate F=h-(d/e,d/e) thus has eigenvalue -1/K, or -1 for the unnormalized matrix. The two scalar modes need not be independent; on 1/13(1,5), the gap points (1,8),(2,3),(5,1) are noncollinear, so both are independent. Every stationary class has the same centroid (d/e,d/e), even if the classes are multiple. More explicitly, starting from c,
~~~
 E h(X_t)=(d/e,d/e)+(-1/K)^t F(c).
~~~

**Staircase proof.** If adjacent minimal generators are (x,y),(x',y') with x'>x and y'<y, their outgoing weight is c'=-(x'-x) mod d. Because both generators have the same weight, q(y-y')=x'-x mod d, and their two positive differences are each <d. Thus their gap is exactly h(c'). The extreme generators of the weight-c module are (0,q^(-1)c mod d) and (c,0). Summing all gap vectors telescopes to these intercepts, i.e. to (d,d)-h(c) on the core. Divide by the K outgoing syzygies. This proof keeps the directions that would be invisible in an unmarked count of Tor lengths.

**Exact stationary covariance.** For any stationary law let Sigma=E[F(X_0) F(X_0)^T]. The covariance at lag t is (-1/K)^t Sigma, by conditional expectation; no reversibility is needed. Consequently for K>1 the covariance of N^(-1/2) sum_{t=0}^{N-1}F(X_t) tends to [(K-1)/(K+1)] Sigma, whereas at K=1 the centered coordinate alternates deterministically and its sum stays bounded. For any start, the increments F(X_(t+1))+F(X_t)/K are bounded martingale differences. In any fixed real projection their partial sums differ from (1+1/K) times the accumulated centered gaps by a bounded endpoint term. This gives the usual Azuma concentration for the accumulated marked gaps, even without knowing the rest of the spectrum. These are gaps between the generators, not the absolute bidegree shifts L_i.

This is a result for the cyclic toric model; the analytic Habiro comparison is still open.
