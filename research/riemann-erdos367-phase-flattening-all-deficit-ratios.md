# Quadratic phase flattening is optimal at every fixed Pell deficit ratio

[The marked Pell phase-bank theorem](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) gives an upper error O(M⁻²) for an evenly spaced positive M-arm bank, and a matching lower bound when the geometric deficit ratio r<1/2. The r<1/2 condition can be removed. For every fixed 0<r<1 the optimum is Θ_r(M⁻²), with constants allowed to depend on r and the base.

The transfer has form D=P*λ, where |P̂(k)|≥c/(1+k²) for nonzero k and λ is the geometric probability measure on the phase circle. For a positive M-arm probability bank μ, apply the Fejér estimate to **ν=λ*μ**, not to μ. If the uncombined geometric weights are w_j=(1−r)r^(j−1) and the bank weights are a_i, the combined atomic weights of ν satisfy
```
Σ_x ν{x}² ≥ Σ_(i,j) a_i² w_j² 
            ≥ [(1−r)/(1+r)] / M.
```
Colliding atom locations only improve this inequality because all masses are nonnegative. The proof also works for an arbitrary λ with a nonzero atomic part, taking the squared masses of just those atoms.

Let B=(1−r)/(1+r) and L=ceil(2M/B). The nonnegative Fejér kernel K_L has K_L(0)=L+1. Integration against ν×ν, retaining diagonal terms and dropping the other nonnegative contributions, gives
```
Σ_(|k|≤L) (1−|k|/(L+1)) |ν̂(k)|² ≥ (L+1) B/M ≥ 2.
```
After removing k=0, the unweighted square sum over 0<|k|≤L is at least one. Thus
```
||P*ν − mean(P)||∞ ≥ ||P*ν − mean(P)||₂ ≥ c/(1+L²).
```
This is the desired Ω_r(M⁻²) lower bound. The original evenly spaced construction supplies the upper bound; no harmonic of λ is required to be individually nonzero or bounded away from zero.

This closes the phase-bank optimization in the marked varying-ratio quota model. It neither interchanges M with the large-label limit nor gives a bound for unrestricted Erdős #367.
