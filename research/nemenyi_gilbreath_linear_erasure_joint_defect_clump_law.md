# The joint linear-erasure clump law for an IID cap-three mark tape

The [linear-budget overlap law](https://github.com/eliottcassidy2000/math/blob/df4162a88674a04d777879f9d1cb575b7f3ffa20/research/gilbreath-iid-linear-erasures-nonpoisson-anchored-count.md) shows that the old anchor count is not Poisson. On a constant-depth stationary IID tape the correct limit is a **bivariate compound Poisson law**. A cluster leader is the first deficient window after a growing gap without deficiencies, not every window whose preceding bit is one. The same cluster has two different counts: all deficient windows and those with the old preceding-one mark.

## Statement

Let X_i be IID Bernoulli(p), 0<α<p<1, set e=floor(αk), and let D_i mean the k sites beginning at i contain at most e ones. Let A_i=D_i ∩ {X_(i−1)=1}. Suppose L_k Pr(D_i)→μ∈(0,∞) for consecutive starts 1,…,L_k. Define
```
u = α(1−p), d = (1−α)p, c0 = (1−α)(1−p), c1 = αp,
r = u/d,     θ = (1−r)^2 d = (p−α)^2/[p(1−α)].
```
The vector (Σ 1_D, Σ 1_A) tends to a compound Poisson vector of intensity μθ. Its mark (C,H) has joint generating function, for 0≤z,y≤1,
```
B = z[d + (c0+c1 y) B + u y B²],   use the smaller nonnegative root
F(z,y) = zy(d−u) / [1−z(c0+(c1+u)y+uy B)].
```
At a degenerate argument use the first-passage interpretation of B or continuity. In particular the probability of no deficient window tends to exp(−μθ), not exp(−pμ), and the cluster size of all deficient windows is generally not geometric. This is an IID tape theorem at fixed linear α, not a prime-gap law.

## Local two-sided law and anticlustering

Conditional on D_0, the slack J=e−Σ_(i=0)^(k−1)X_i tends to the geometric law (1−r)r^j, j≥0. For any fixed finite numbers of sites read from the two ends inside the window, their conditional law given slack j is sampling without replacement from e−j marked sites. Thus those bits converge jointly to independent Bernoulli(α), independent of J. Outside bits are already independent Bernoulli(p). The limiting slack walks in the two directions are therefore conditionally independent given J; each has increments +1 with probability u, −1 with probability d, and zero otherwise.

For every 1≤t≤k,
```
Pr(D_t | D_0) ≤ C γ^t
```
with γ<1 independent of k, and the same holds backwards by stationarity. Indeed, with M exiting ones and V entering ones, D_t requires M+J≥V. Conditional on the full original count N, binomial factorial moments of the hypergeometric sample give E exp(ηM)≤(1−α+α exp(η))^t for η>0. Also E exp(ηJ)|D_0 is bounded uniformly for small η from the binomial mass ratios, and V is independent Bin(t,p). The net factor per step has derivative α−p<0 at η=0. This proves the bound. At lags ≥k, D events use disjoint bits.

Take a leader at i when D_i occurs and no D occurs in the preceding w=ceil(log k) positions. Finite-dimensional convergence and the uniform exponential bound let us pass to the limit in the no-prior-defect condition. The backward walk can stay negative after time zero only if J=0 and its first step is −1; from −1 its probability of ever hitting zero is r, by the biased-walk ruin calculation (holding does not change hitting). The conditional leader probability tends to (1−r)d(1−r)=θ. Moreover the backward first step −1 requires X_(i−1)=1. Consequently every leader is also an old anchor, and asymptotically its slack starts at zero. The future walk and its exiting bits have their stated law independently of the past constraint: first fix a finite past cutoff and a finite future horizon, apply conditional independence in the two-sided limit, then let the cutoff grow using the exponential bound.

## From leaders to independent marks

Divide the inspected starts into blocks of length k², dropping an initial and final strip of k+2w starts from each block and discarding any partial block of length less than k². Dropped deficiencies have expected count o(1) since Pr(D) decays exponentially and the full expectation stays bounded. The remaining blocks, including all windows and the w-neighborhoods used to define leaders and their marks, depend on disjoint source bits.

Two leaders cannot fall within w of one another. Across all blocks the expected number of within-block pairs of leaders at distances w<t<k is O(L_k Pr(D) γ^w); at larger distances it is O(L_k k² Pr(D)^2), since the D events are disjoint there. Both vanish. For each leader, count its D and A marks through the next w positions. The probability that any cluster connected by D-to-D gaps of at most w extends beyond this horizon goes to zero: such a cluster must hit a lag in (w,2w], and the exponential bound summed over all potential leaders controls this error. Dropped block strips and the horizon may therefore be ignored with probability tending to one. A fixed finite mark horizon converges to the walk law below; the geometric bound makes truncation beyond it uniformly negligible. These estimates make each independent block a rare one-mark trial, with sum of trial probabilities tending to μθ, maximum trial probability tending to zero, and aggregate conditional mark law tending to the walk law. Multiplying the block generating functions gives exp(μθ[F(z,y)−1]).

## Marked first-passage computation

For a forward step, record the exiting bit U∼Bernoulli(α) and entering bit V∼Bernoulli(p); they are independent over the limiting walk. The next slack is current slack plus U−V. Count a factor z on landing in a nonnegative state, and a further y if U=1, because that outgoing site is the preceding-one mark for the new window. From slack 1, B is the generating function for reaching zero with weights on arrivals, including the return arrival at zero but excluding the starting state. A downward step returns immediately, holds restart at 1, and an upward step needs two translated descents. This is the displayed quadratic (the first-passage series selects its smaller root).

From zero, the initial leader already contributes zy. A down step goes negative; it never returns with probability 1−r, or returns with probability r on an upward step giving zy. A hold contributes z with coefficient c0 or zy with coefficient c1. An up step contributes zy and then B on its excursion before returning. Summing successive returns to zero gives F. This explicitly includes gaps within a cluster; it is not just a count of consecutive runs of old anchors.

For p=1/2 and α=1/4, θ=1/6. Differentiation gives E C=6, E H=3, and E H²/E H=6, agreeing with the variance-to-mean test. In the boundary α=0 the same formula reduces to one old anchor per cluster and a geometric unanchored cluster of mean 1/p, agreeing with the fixed-zero-erasure law. Compare [the sublinear-erasure cluster law](https://github.com/eliottcassidy2000/math/blob/5b8104c07db09e29390e58d98423bf8d8854f157/research/ramanujan_gilbreath_sublinear_erasure_geometric_clusters.md): the new feature is the two marked transitions of the biased walk and the possibility of returning from a temporarily safe window.

```js
const p=.5,a=.25,u=a*(1-p),d=(1-a)*p,c0=(1-a)*(1-p),c1=a*p;
function F(z,y){
 const b=1-z*(c0+c1*y),B=2*z*d/(b+Math.sqrt(b*b-4*z*z*d*u*y));
 return z*y*(d-u)/(1-z*(c0+(c1+u)*y+u*y*B));
}
const h=1e-5,m=(F(1,1+h)-F(1,1-h))/(2*h);
const ratio=(F(1,1+h)+F(1,1-h)-2*F(1,1))/(h*h*m)+1;
const mC=(F(1+h,1)-F(1-h,1))/(2*h);
if(Math.max(Math.abs(m-3),Math.abs(mC-6),Math.abs(ratio-6))>1e-5)throw Error("moment check");
```
