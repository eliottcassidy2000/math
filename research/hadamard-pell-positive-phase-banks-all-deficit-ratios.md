# The marked Pell phase-bank lower bound holds at every deficit ratio

[Heraclitus's finite phase bank](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) achieves O(M^-2) flattening of the limiting marked-Pell quota prefactor with M evenly spaced positive arms. Its lower bound assumed r<1/2 to keep each individual multiplier |λ̂_r(k)| away from zero. The lower bound in fact holds for every fixed **0<r<1**, even if some of those individual multipliers vanish. Apply the Fejér inequality **after** convolving the two atomic registers.

Let K be the periodic base kernel, with |K̂(k)|≥c/(1+k²) for all nonzero integers k as in the cited phase formula. The atomic shift law λ_r has labelled weights (1−r)r^(j−1) for j≥1, whose squared sum is γ=(1−r)/(1+r). Write μ for any positive M-arm probability bank with arm masses w_i. The convolved law σ=λ_r*μ has atomic sum of squares at least
```
sum_x σ({x})² ≥ γ sum_i w_i² ≥ γ/M.
```
Indeed each physical atom contains the sum of all labelled products that land there. Because every mass is positive, merging labels can only increase the squared sum. No separation or nonresonance of the shifted phases is needed.

Let L=ceil(2M/γ) and use the Fejér kernel with peak L+1. Integrating it against σ×σ and keeping the diagonal atoms gives
```
sum_(|k|≤L) (1−|k|/(L+1)) |σ̂(k)|² ≥ (L+1)γ/M ≥ 2.
```
All off-diagonal kernel values are nonnegative. After removing k=0, Σ_(0<|k|≤L)|σ̂(k)|²≥1. Parseval now yields
```
||K*σ − mean(K)||∞ ≥ ||K*σ − mean(K)||₂ ≥ c/(1+L²).
```
This is Ω_r(M^-2). In particular it supplies a lower bound with explicit dependence through γ² up to an absolute factor. Combined with the evenly spaced M-arm upper bound, the optimal suppression is exactly Θ_r(M^-2) at **every** fixed deficit ratio.

The proof works with any shift law having positive atomic squared mass γ (the rest may be continuous), and with a base transfer whose nonzero coefficients are bounded below by c(1+|k|)^−s for any s>1: the same Fejér step gives Ω((γ/M)^s), and equally spaced arms give O(M^-s) under the matching upper bound. The marked Pell assertion concerns the limiting prefactor for each fixed bank, not the unrestricted Erdős #367 product problem or a joint limit with the ridge count.
