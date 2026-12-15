# Linear erasures break the anchored Poisson law, even with fair bits

The [sublinear-erasure anchored limit](https://github.com/eliottcassidy2000/math/blob/99daba80a51cb2f63504e701b0674270c1d7219f/research/weil_gilbreath_markov_wall_poisson_sublinear_erasures.md) is sharp in its order of budget for a general Poisson assertion. Fix 0<α<1/2, set e=floor(αk), and take consecutive length-k windows in an IID fair tape. Let A_i mean the predecessor bit is 1 and the window has at most e ones. There are lists with expected anchor count approaching μ>0 for which the count does not approach Poisson(μ).

In fact, let p_k=P(A_i), take N=floor(μ/p_k) consecutive starts, and write Z for the number of anchors. The following bound holds:
```
limsup P(Z>0) ≤ (1−α) μ.
```
This contradicts the Poisson probability 1−exp(−μ) for every sufficiently small positive μ (for instance 0<μ<2α, by 1−exp(−μ)≥μ−μ²/2).

## Proof

Given A_i, let M be the number of marks in its k-bit window. The shifted interval loses its first bit and gains one new bit. For A_(i+1) to occur, the lost first bit must be 1, because that is its predecessor. Conversely once that bit is 1, the new window cannot have more marks than the old one, regardless of the incoming bit. Thus on A_i, the next anchor occurs *exactly* when the first bit of the current window is 1. Exchangeability gives
```
P(A_(i+1) | A_i) = E[M | M≤e]/k → α.
```
For the limit, M has binomial (k,1/2) law before conditioning. Successive downward mass ratios at and below e are at most e/(k−e+1), bounded below one. The conditional downward slack e−M therefore has bounded mean, proving the limit.

Let C count starts of consecutive streaks of anchors in the N tested positions, counting an anchor at the first position as a start. Then {Z>0}={C>0} and
```
E[C] = p_k + (N−1) p_k (1−P(A_(i+1)|A_i)).
```
Since p_k→0, this tends to (1−α)μ and P(C>0)≤E[C]. No exchange of a limiting second moment is needed.

The conclusion concerns the original single-predecessor anchoring rule. It neither precludes a different declustering rule at linear budget nor identifies the linear-budget cluster law. The tape is IID, not the actual prime tape.
