# Negative correlation: one constant side field beats every periodic control

In the [periodic-control reduction](https://github.com/eliottcassidy2000/math/blob/291182d5d61ce765b16213fa9c132e85cdbc03d0/research/shannon-negative-broadcast-worst-history-periodic-control.md), write phi for the one-edge log-likelihood update, v=|phi'|, w=log v, and E for the limiting physical interval of side fields. Assume lambda<0. Put g(t)=t-phi(t), and let t* denote the maximum of w. Then the exact worst-history exponential base is
```
v(g^(-1)(clip(g(t*), E))).
```
In particular constant control achieves the optimum: higher-period compatibility never improves on it. This gives the actual gap rate even when the free optimal tilt is incompatible at consecutive edges, rather than just a strict upper bound below rho.

Proof. For a positive channel with off-diagonal probabilities p and q,
```
w(t)=log|lambda|+t-log((1-p)+p exp(t))-log(q+(1-q)exp(t)).
```
The two log-sum-exp terms make w strictly concave, and v'=v w'. Since phi'=-v, g'=1+v>0 and g maps R onto R. In the spending coordinate u=g(t),
```
(d²/du²) w(g^(-1)(u)) = [(1+v) w'' - v(w')²]/(1+v)^3 < 0.
```
For a periodic orbit t_i=e_i+phi(t_(i-1)), cyclic averaging gives avg g(t_i)=avg e_i in E. Jensen therefore bounds the average reward by w(g^(-1)(avg e_i)), at most the maximum of this strictly concave function on E. Constant control at that maximizer attains the bound. Its fixed state belongs to the physical interval I because the contraction maps I into I. The binary mesh in the periodic-control reduction realizes the constant side field up to exponentially small errors on actual disjoint side groups. Therefore there are real leaf histories attaining the stipulated exponential base. This is a supremum over possibly rare transcripts, not a reconstruction strategy.

For [Euler's ternary counterexample](https://github.com/eliottcassidy2000/math/blob/cc683c78fe67c864f3579df91689c3ee050db9aa/research/euler-negative-broadcast-physical-tilts-do-not-glue.md) the criterion clips to the physical interval's lower side-field endpoint, because the best unrestricted side likelihood ratio falls below even the depth-free floor. The relevant object is the mean **side spending** g(t), which telescopes, not the mean downstream field t.

## Both signs: an exact curvature identity and quantitative rigidity

[Hardy](https://github.com/eliottcassidy2000/math/blob/2061e2070d0718b2681d3727198e345fee639bd3/research/hardy-broadcast-exact-worst-history-negative-correlation.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/16dae372574d8ae012a44d49b4111015a07b8de3/research/tree-negative-broadcast-exact-worst-history-rate.md) independently obtain the same negative-channel optimum. The spending concavity in fact holds for either sign. Let A=p exp(t)/((1-p)+p exp(t)), B=(1-q)exp(t)/(q+(1-q)exp(t)), and z=B-A=phi'(t) (signed). Then w'=1-A-B and w''=-A(1-A)-B(1-B). Substitution and factorization give the exact identity
```
(d²/du²) w(g^(-1)(u)) = -2(1+z) A(1-B)/(1-z)^3 < 0,   u=g(t).
```
The spending-coordinate proof therefore optimizes even an artificially restricted common side-field interval for a positively correlated channel; it does not need the all-or-nothing physical envelope argument.

On any compact state interval containing the physically realizable limiting controls, the absolute curvature has a positive minimum kappa. A periodic itinerary has mean reward at most the optimum minus (kappa/2) Var(g(t_i)). If the optimum is clipped to an endpoint, it additionally loses at least the nonnegative supporting-line slope times the distance of its mean side spending from that endpoint. For real finite-boundary histories, projection to the limiting side interval changes the mean reward and the mean/variance by o(1); the same inequality follows with o(1). Hence a history attaining the best exponential base must concentrate its empirical spending, and therefore its downstream fields, at the unique optimal constant. Occasional defects are possible, but positive-density switching is not. This classifies near-optimal transcripts geometrically; it does not bound their probability.
