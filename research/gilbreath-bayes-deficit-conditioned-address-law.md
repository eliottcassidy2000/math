# The prefixes carrying the Bayes deficit have an exact limiting address law

The [single-mode Bayes asymptotic](https://github.com/eliottcassidy2000/math/blob/d64509af7d8924b8b8905dbc096be80c015d3450/research/gilbreath-switching-law-bayes-deficit-exact-exponential-rate.md) determines the remaining advantage after m bits. It also determines **which physical prefixes carry that advantage**. Weight each surviving m-bit word by h(a_m), where a is the subtract-one/double state and words reaching zero are killed. Normalize to a probability. These are exactly the relative contributions to the remaining deficit in the [prefix formula](./gilbreath-switching-law-prefix-bayes-deficit.md), since the common 3^(−m) cancels.

Let λ, φ, ψ be the positive Perron rate, right and left data of T, normalized by ψ(φ)=1. Then for every fixed initial prefix and every fixed terminal-state report the limiting laws are explicit:

- The initial address converges to the Markov chain started at 1 with
```
  P*(a,a−1)=φ(a−1)/(λ φ(a)),   P*(a,2a)=φ(2a)/(λ φ(a)),
```
and no transition to zero. For a fixed surviving prefix of length r the limit probability is φ(a_r)/(λ^r φ(1)).
- The final state converges in total variation to **ψ_a h(a)/ψ(h)**, not the stationary law of that chain.
- A window at a distance tending to infinity from both ends converges to the stationary process with state law **π_a=ψ_a φ(a)** and transitions P*. The count of declared ones there is a physical statistic, not a fair or 2:1-biased tape.

These are exact boundary versus bulk limits; exponential errors for fixed initial or terminal windows come from the spectral separation in the earlier proof.

## Why the three reports differ

For a fixed initial word the remaining weight is (T^(m−r)h)(a_r); divide by (T^m h)(1) and take the positive-mode limit. For the endpoint, apply the same operator bound to h times an arbitrary indicator: these test vectors all have weighted norm ≤‖h‖, giving uniform total variation. For an interior window, write its contribution using T^i on the left, a product of the named transition matrices restricted to the window, and T^(m−i−r)h on the right. Replacing both outer operators by their rank-one limits gives π and P*. This argument keeps the original address bits rather than just reconstructing a state count.

A scalar recurrence supplies the final-state read exactly from λ up to scale:
```
 ψ_(a+1) = λ ψ_a − 1_{a even} ψ_(a/2).
```
Indeed the incoming branches for a are a+1 and, when even, a/2. Positivity follows from the Perron theorem, not by formal extrapolation of a rounded λ.

The bulk fraction of ones is strictly below one half. In stationarity apply the drift identity to a itself: a doubling step adds a, a subtract-one step loses 1, so
P*(subtract one)=E_π[a·P*(double|a)]>P*(double).
The mean state is finite because φ lies in the exponentially weighted space and ψ in its weighted dual; strictness follows from positive stationary support on states a>1. Thus the prefixes dominating the late Bayes advantage are biased toward zero even though the underlying reference address law has ones with probability 2/3. This distinguishes the hard-to-decide tape from the unconditional input. It is entirely in the synthetic cap-three experiment.
