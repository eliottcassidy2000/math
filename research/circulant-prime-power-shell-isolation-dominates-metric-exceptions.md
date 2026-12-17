# A single isolated shell asymptotically accounts for metric ambiguity

In the [exact packet-lock graph](https://github.com/eliottcassidy2000/math/blob/2a413b3cab44b1f72b70b6016a813f993b7329d9/research/ramanujan-cyclic-prime-power-simplices-full-packet-lock-graph.md), the labelled cyclic simplex of order p^e has aliases beyond converse just when its e-level graph disconnects. The [sharp rarity exponent](https://github.com/eliottcassidy2000/math/blob/82ea2d435a87dd8c7c4723a881a4e7b4a469a049/research/circulant-prime-power-metric-exception-sharp-sqrt-n-log-n-rate.md) bounds this by exp(−Θ_p(√(e p^e))). The following identifies the dominant cuts and gives an asymptotic equivalent (at fixed odd p, e→∞) in exact one-shell quantities.

Define q=(p−1)/2 and r_p(t)=2^(−pt) Σ_h binom(t,h)^p, the probability that p independent fair binomial variables of length t agree. Set
```
J_l = ((p^(l−1)−1)/2) [−log r_p(p^(e−l))],
B_l = q (p^(e−l)−1) log 2,
M = min_l (J_l+B_l).
```
All logs are natural. Then the probability of a disconnected lock graph is
```
(1+o_p(1)) Σ_(l=1)^e exp(−J_l−B_l).
```
Conditional on any ambiguity beyond converse, with probability 1−o_p(1) the graph has one singleton and one component containing every other level. Thus the exceptional metric fiber is usually of size four, not larger.

## Why a singleton has this cost

The shell i<l has q p^(l−i−1) independent parents for the test at level l. Each parent contributes r_p(p^(e−l)); summing the number of parents over i gives (p^(l−1)−1)/2. This is the incoming charge J_l. In shell l, absence of every later edge says every parent has equal child plus counts at every lower level. Read from singletons upward: each independent root tree is constant on its leaves. This gives the outgoing charge B_l. The incoming shells and the outgoing shell have independent signs. Consequently the singleton probability is exactly exp(−J_l−B_l).

## Any cut with a second enclosed level pays extra

The event separating levels 1 and e costs at least the absence of edge 1—e, with probability exp(−Ω_p(p^e)). Otherwise consider a separated set S excluding 1 and e, with k=min S and l=max S.

Incoming tests to l on source shells i<k give q Σ_(i<k) p^(l−i−1) independent parents. They cost J_l times the ratio of this sum to Σ_(i<l) p^(l−i−1), which is 1−O_p(p^(1−k)) when k grows. Outgoing tests from k to **all** levels above l force constancy within each depth-l coset in that shell, without requiring different such cosets to agree. They cost q(p^(e−k)−p^(l−k)) log 2. This is (1−p^(l−e)) times q p^(e−k) log 2 and is independent of the incoming tests.

Here −log r_p(p^s)=Θ_p(1+s) by the central binomial atom and its maximum bound. Balancing J_l and B_l therefore gives M=Θ_p(√(e p^e)); one can use l nearest to (e−log_p e)/2. If k≤e/3, the outgoing cost alone is Ω_p(p^(2e/3)) since l<e. If l≥2e/3, absence of 1—l alone has that order of cost. In the remaining central range both relative errors above tend uniformly to zero. For |S|≥2 we have B_k≥pB_l, so the total cost is at least (1−o_p(1))(J_l+pB_l).

When J_l>2M this already exceeds (1+δ_p)M for a fixed δ_p>0 and large e. Otherwise J_l≳_p e p^l in the central range implies p^l≲_p p^(e/2)/sqrt(e), hence B_l≳_p √(e p^e)≳_p M. Since J_l+B_l≥M, the same conclusion follows with a possibly smaller fixed δ_p. Summing the bound over at most 2^e cuts costs negligible relative to exp(−M). The intersection of two different singleton events implies either a separated set of size two excluding endpoints or the separation of 1 and e; these intersections are negligible by the same estimate. This proves the equivalent and the conditional statement.

This uses the named [child-sum/partition census](https://github.com/eliottcassidy2000/math/blob/b1d78bdc0ded3a788f153cf703fb4233467602b2/research/circulant-tournament-shell-fiber-census-via-child-sum-polynomials.md) for the exact local atom, a cut argument for global connectivity, and the prime-run lesson that a single low-cost observation does not control a whole block. No independent-edge model is assumed; independence is only taken across disjoint sign shells and disjoint parent cosets inside one named test. This does not give any probabilistic law on actual prime gaps.
