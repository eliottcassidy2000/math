# Uniform random folds give an exact size chain

The [shared-fold charge identity](https://github.com/eliottcassidy2000/math/commit/271dfad7e29affeee0bbef021b9e7e96031e7cb2) and [periodic midpoint clock](https://github.com/eliottcassidy2000/math/commit/6689df31fa2c80fa6543011d510dc98bfc83e853) apply to different kinds of driver control. Here take independent, uniform integer drivers from 0,…,C, C≥2. The entrance can be any step-two interval contained in [0,C]; it need not start at the parity floor. This bank stays in [0,C]. The exact reset distribution depends only on its size, even though particular driver sequences also depend on its location.

Use k for the number of adjacent pairs in the current interval, so endpoints are a and a+2k. At k>0 a strict decrease occurs exactly when e=a+u for 1≤u≤2k−1. The other drivers preserve k. Conditional on a decrease, u is uniform on that range and the new pair count is
```
k' = k − ceil(min(u,2k−u)/2).
```
Indeed the next largest height is max(u,2k−u) and the next smallest is u mod 2. Thus the waiting time to leave k is geometric with parameter (2k−1)/(C+1); the destination law is the displayed uniform image, independent of the waiting time. This holds even if nonshrinking steps translate or reflect the interval, because the conditional law is the same at every location. It gives an exact recursion for the reset distribution, including its probability generating function: G_0(z)=1 and
```
G_k(z) = z sum_(u=1)^(2k−1) G_(k−ceil(min(u,2k−u)/2))(z)
         / [C+1 − (C+2−2k)z].
```

**Linear expected time, uniformly in the entrance.** If k≥1, then
```
C+1 ≤ E[T_k] ≤ (3−2/k)(C+1).
```
A first singleton always passes through size two by the two-to-one property, so its last waiting time alone has mean C+1. For the upper bound divide the expectation by C+1 and induct on k. At k=1 equality holds. For k≥2 one has k'≥1, and the sum of min(u,2k−u) is k². Hence E[k']≤3k/4 and E[1/k']≥4/(3k) by convexity. The bound follows from the recursion, since 1/(2k−1)≤2/(3k). For instance k=2 gives exactly 4(C+1)/3 and k=3 gives 22(C+1)/15. The strong Markov property and Markov's inequality give P(T_k>6(C+1)j)≤2^(−j) for integer j≥0, at every starting location.

Having uniform *one-time marginals* is much weaker than the assumption: choose one uniform driver once and reuse it forever. The marginal at every step is uniform, but on the event that the driver is zero, no nontrivial interval ever resets. Thus this is a benchmark for fresh randomness, not a deduction about prime gaps from their histogram, and not a proof of Gilbreath's conjecture.
