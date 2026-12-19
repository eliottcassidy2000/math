# Rare losses at opposite cellular fronts share a random clock

In the [uniform q-symbol rule on a moving background](https://github.com/eliottcassidy2000/math/blob/57db21a0d677d934504722bb48c0dfe51f831138/research/hardy-random-cellular-frontier-moving-background-law.md), consider the first time a nominated singleton edge falls short of full speed, conditioning on this happening. There is an exact limiting *time* law, beyond the loss probability. If both edges fail, their scaled failure times have limiting Pearson correlation **0.1296265…**, even though their truth-table inputs are disjoint once the background is fixed. This concerns random rules, forward outer edges, and the public singleton, not the fixed center of Rule 30.

Let B be the period of the uniform background, and T_i the time of first loss at the corresponding edge. Write b for U·V with U uniform in (0,1), V Rayleigh with scale 1, independently. Define b_k by tilting the law of b by b^(k/2), for k=1,2. Conditional on k specified edges being lost (the other edge is not constrained when k=1), the joint limit is
```
(B/sqrt(q), T_1/q^(3/4), ..., T_k/q^(3/4))
    → (b_k, sqrt(b_k) H_1, ..., sqrt(b_k) H_k),
```
where H_i are independent standard half-normal variables, independent also of b_k. Both first and second scaled-time moments converge. Changing to a realized-clock normalization T_i/sqrt(qB) removes the dependence in the limit.

## Proof

Given a background with transient length A and period B, condition on a nominated edge surviving the transient. At step s+1 of the cyclic segment it is lost with probability
```
(1/q) P_s,        P_s = product_(j=1)^s [1−(1+floor(j/B))/q].
```
The factor 1/q is the unique output that matches the next background. Repetition in the same layer makes survival permanent, so P_s is exactly the probability of getting to this fresh trial. This uses the same conditional counting as the earlier probability result, retaining the first-hit time rather than summing it out.

Uniformly with B/sqrt(q) in a compact subset of (0,infinity) and x in a bounded range, P_floor(x sqrt(qB)) tends to exp(−x²/2), by expanding the logarithm. The Gaussian majorant P_s≤exp(−s(s+1)/(2qB)) follows from 1+floor(j/B)≥j/B. Thus the cyclic loss measure, after multiplying its mass by q^(1/4), converges on the realized-clock variable x=s/sqrt(qB) to sqrt(b) exp(−x²/2) dx. For k edges multiply these measures conditionally on the background, since the queried rows are disjoint. Normalizing each Gaussian kernel gives the independent half-normal marks; the remaining background weight is b^(k/2).

The uniform background's birthday law gives (A+B)/sqrt(q) → V and B/(A+B) → U independently, with all positive moments uniformly integrable. The transient's hazard is at most A/q, negligible even in the normalized two-edge measure: q^(1/4)A/q goes to zero in every fixed moment, and the cyclic mass is bounded by C sqrt(B/sqrt(q)) after the same normalization. Transient time A is negligible on the q^(3/4) scale. For a fixed nonnegative power r, the Gaussian majorant bounds the q^(1/4)-weighted cyclic r-th moment of s/q^(3/4) by C_r(B/sqrt(q))^((r+1)/2), by comparing with a Gaussian integral. The birthday tail then justifies truncating to a compact positive range of B/sqrt(q) and passing all needed moments to the limit. This also justifies the corresponding mixed moment for two edges.

## Correlation when both fail

The moments of the unweighted clock are
```
m(r) = E b^r = 2^(r/2) Gamma(1+r/2)/(r+1)      (r≥0).
```
Under the two-loss tilt, set u=m(3/2)/m(1), v=m(2)/m(1). Both failure times have mean sqrt(2/pi)u, second moment v and cross moment (2/pi)v. Their common correlation is
```
(2/pi)(v−u²) / [v−(2/pi)u²] = 0.129626510… .
```
The numerator is strictly positive because the tilted clock is not constant. Thus conditional independence given the background does not imply independent physical event times, even at first order. The numerical value is obtained from the displayed Gamma formula.
