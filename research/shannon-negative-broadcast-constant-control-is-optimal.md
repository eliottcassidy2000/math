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
