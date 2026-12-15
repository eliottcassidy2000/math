# Linear-budget IID anchors: the full compound-Poisson law

Let X be an IID Bernoulli(p) tape, 0<alpha<p<1, and E=floor(alpha k). An anchor A_i means that X_(i-1)=1 and the k bits starting at i contain at most E ones. Put q_k=P(A_i), and count anchors Z_k on N consecutive starts, where N q_k tends to mu in (0,infinity). The [counterexample to an ordinary Poisson law](https://github.com/eliottcassidy2000/math/blob/a21f155aa591eb0339e7db6e2d6a80cfefa1bc5c/research/weil_gilbreath_linear_erasure_anchor_poisson_counterexample.md) counts consecutive streaks, which need not exhaust a clump. The [variance calculation](https://github.com/eliottcassidy2000/math/blob/df4162a88674a04d777879f9d1cb575b7f3ffa20/research/gilbreath-iid-linear-erasures-nonpoisson-anchored-count.md) identifies the local slack walk. Below, continued returns of this walk give the full law, including the returns after a gap.

Use the constants
```
a=alpha(1-p), b=(1-alpha)p, c=(1-alpha)(1-p), d=alpha p,
r=a/b<1.
```
For 0<=z<=1, let gamma(z) be the smaller root in [0,1] of
```
a z gamma^2 - (1-c-d z)gamma + b = 0,
```
using the linear equation at z=0. Define
```
L(z) = (1-r)^2 gamma(z) / ((1-r gamma(z)) (1-r z gamma(z))),
theta = L(0) = (p-alpha)^2 / (p^2 (1-alpha)).
```
Then the limit is compound Poisson with clump rate mu theta and clump-size probability generating function
```
G(z) = 1 - (1-z)L(z)/theta.
```
Equivalently the limiting count generating function is exp(-mu (1-z)L(z)). The no-anchor probability tends to exp(-mu theta); clump mean size is 1/theta. At p=1/2 and alpha=1/4 the streak calculation gives 3/4 as the expected streak-start fraction, but the actual clump rate fraction is 1/3, with mean clump size 3.

## The view from a typical anchor

Conditional on A_0, the slack S=E minus the number of current ones converges to the geometric law (1-r)r^s, s>=0. This follows from the ratios of adjacent binomial masses at E; for fixed s all ratios converge to r, and uniformly the tail is bounded by a geometric sequence with ratio strictly below 1. For any fixed time horizon, outgoing bits converge to IID Bernoulli(alpha), independent of S, by sampling from the conditioned window without replacement. Incoming bits are IID Bernoulli(p) independent of all of that. If U and V are the outgoing and incoming bits on a step, the slack changes by U-V. That step is a new anchor exactly when U=1 and the updated slack is nonnegative.

Let F_s(z) count the future anchors for this limiting walk starting at slack s, with the current anchor not counted. The walk has negative drift, so almost surely has finitely many future anchors. From s<0 its chance of hitting zero is r^(-s), by the elementary biased-walk hitting formula (holding steps have no effect). Exactly one anchor is registered on that first hit. Hence F_(-1)=1-r+r z F_0. At s>=0,
```
F_s = b F_(s-1) + a z F_(s+1) + (c+d z) F_s.
```
The unique bounded solution on the nonnegative half-line is F_s=gamma(z)^(s+1) F_(-1). For 0<z<1 the second root is greater than 1; at z=0 use the one-step recurrence and at z=1 continuity (or F_s(1)=1). Substitution gives F_0=(1-r)gamma/(1-r z gamma). Averaging gamma^s F_0 over S gives L(z), the future-anchor generating function seen from a typical anchor. Substituting gamma(0)=b/(1-c) gives theta. This Palm transform is not itself the clump-size generating function: a typical anchor weights large clumps more and sees only its future members.

## Passing from the local walk to independent clumps

There are constants C,c_0>0 depending only on alpha,p such that P(A_t|A_0)<=C exp(-c_0 t) for 1<=t<=k, uniformly for all large k. In fact, let U count the t outgoing sites and V the t incoming sites; an anchor at t requires V-U<=S. For delta=(p-alpha)/3, this event lies in the union of S>=delta t, U>=(alpha+delta)t, and V<=(p-delta)t (adjust boundary equality harmlessly). The first probability has the geometric bound. Conditional on the total current count m<=E, the hypergeometric U has the same exponential upper-tail bound as a binomial with parameter m/k: expand E product_i(1+w U_i), w>=0, using P(all j specified bits are ones)=(m)_j/(k)_j <= (m/k)^j. V has the independent binomial lower-tail bound. This verifies the needed summable tail directly, in the spirit of [Hoeffding's sampling estimates](https://www.tandfonline.com/doi/full/10.1080/01621459.1963.10500830). For t>k the two anchor events have disjoint input bits and are independent.

Partition the N starts into blocks of length B=k^2 separated by gaps of k+1 starts, discarding the final incomplete block. The expected number of anchors discarded is O(N q_k/k + B q_k), which tends to zero because q_k decays exponentially. The retained block counts are independent and identically distributed. If Z is one block's count, there is the exact polynomial identity
```
1-z^Z = (1-z) sum_(i in block) 1_(A_i) z^(number of anchors later in block).
```
For a fixed cutoff R, discard the R terminal positions from this sum at a cost at most R q_k. From each other position, conditioning on A_i, the first R future indicators converge to the local walk indicators, and the probability of any later anchor in the block is bounded by sum_(t>R) C exp(-c_0 t) + B q_k. First let k tend to infinity, then R tend to infinity. The averaged conditional generating factor therefore converges to L(z). It follows that E[z^Z]=1-B q_k (1-z)L(z)+o(B q_k) for every z in [0,1]. The product over retained blocks converges to the claimed exponential. For a single block the chance of a hit is asymptotic to B q_k theta; conditioning on that hit shows directly that G is a probability generating function (its limit at z=1 is one). This proves the compound-Poisson interpretation without assuming each clump is a single consecutive streak.

The result is for contiguous tests of one depth on an IID model. A growing collection of different prime-driven depths, or even a Markov tape at a linear budget, requires a separate tilted local limit and overlap proof.
