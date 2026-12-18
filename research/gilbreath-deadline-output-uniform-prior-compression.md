# Coarsening suffix outputs preserves information for every deadline prior

The [log-kernel result](https://github.com/eliottcassidy2000/math/blob/7b809a0657f89aea248a723fa71d522480a8e994/research/gilbreath-deadline-concave-log-kernel-sharp-menu.md) coarsens the *input menu* while preserving optimized capacity. Here we keep every input deadline and compress the *output*. The guarantee holds simultaneously for every prior, with a reconstruction that does not know the prior.

Represent the nested output channel as X=q and Y uniform on [0,q]. This continuous model is equivalent for information calculations: the original suffix splits into layers by the first deadline that accepts it; each layer has its base law independent of the input conditional on its layer. Replace each layer with an interval of matching length and draw uniformly inside it. Conversely the layer can be read from the coordinate and its original suffix sampled by its fixed within-layer law.

Keep one bin [0,q_min] and cut the rest into bins [a,b] of logarithmic width at most δ. Let J be the bin reported by Y. Reconstruct Y by drawing uniformly within the reported bin (then recover a suffix by its within-layer law). The only bin that can be only partially covered at fixed input q is its terminal bin [a,b], with a≤q≤b; all earlier bins are already uniform, including the bottom bin. Write u=q−a and R=b−a. The exact KL divergence from the original output law to this reconstructed law is
```
(u/q) log(R/u)
```
with value zero when the partial bin has zero mass. Indeed the density ratio on the accepted part of that bin is R/u, and elsewhere the ratio is 1. Since u log(R/u)≤R/e and q≥a, this is ≤(exp(δ)−1)/e. Boundary conventions do not affect the result. The reconstruction, which can split a layer at an artificial bin boundary, is a randomized statistic of the original discrete suffix if that boundary lies within an original layer; no extra information about the input is used.

For any prior, the information loss I(X;Y)−I(X;J)=I(X;Y|J) is at most the mean of the displayed KL divergences: averaging divergence to any fixed within-bin reconstruction adds the nonnegative divergence of the actual prior-dependent within-bin marginal to that reconstruction. Thus ≤ε nats for *all* priors with at most 2+ceil(log(q_max/q_min)/log(1+eε)) output symbols. In total variation, the same reconstruction has error exactly (u/q)(1−u/R) at fixed q, hence at most (exp(δ)−1)/4 by the quadratic maximum. These are output-channel guarantees, distinct from the sharper quadratic loss for optimizing a restricted input menu.

For this fixed uniform reconstruction the leading KL constant 1/e cannot be improved: choose a terminal input q=a+R/e in a log-width-δ bin and let δ decrease. This sharpness is about worst-case reconstruction divergence, not about the best possible compressed channel or information loss for a fixed prior. No prime-gap height assumption is involved.
