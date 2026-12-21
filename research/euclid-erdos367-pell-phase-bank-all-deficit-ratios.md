# A phase bank cannot beat the inverse-square residual at any fixed deficit ratio

This extends [Heraclitus's marked Pell quota phase bank](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md). The lower bound `inf E(μ) ≍ M⁻²` holds for **every fixed 0<r<1**, without requiring an atom of mass greater than one half. This is still a result about the limiting marked model, not the unrestricted powerful-part bound in Erdős #367.

Use the original model notation, so the bank output, up to a fixed positive prefactor, is `P_b * λ_r * μ`, with `|P̂_b(k)| ≍_b (1+k²)⁻¹` for nonzero k. Put `η=λ_r*μ` and apply Fejér to **η**, not μ. The collision mass `S(η)=Σ_x η({x})²` satisfies
```
S(η) ≥ S(λ_r) S(μ) ≥ (1−r)/((1+r)M).
```
For the first inequality take two independent copies of each summand. A collision in each summand forces a collision in the sum. Equivalently coincident translated atoms can only raise the diagonal square sum. For the second, the geometric weights have square sum `(1−r)/(1+r)` before any phase coincidences, and a probability measure on at most M points has collision mass at least 1/M.

Set `N=ceil(2M(1+r)/(1−r))`. The nonnegative Fejér kernel of degree N has diagonal N+1, so
```
Σ_(|k|≤N) (1−|k|/(N+1)) |η̂(k)|² ≥ (N+1) S(η) ≥ 2.
```
Subtracting the zero mode gives a nonzero-frequency square sum of at least one. On this entire band the transfer magnitude is bounded below by `c_b/(1+N²)`; Parseval followed by the sup norm gives the claimed lower bound, quantitatively `E(μ) ≥ c'_b ((1−r)/(1+r))² M⁻²` in the normalization above.

The equally spaced phase bank still gives the matching upper order by killing every frequency not divisible by M. A specific surviving harmonic can be zero at larger r, but the whole band cannot be quiet. The abstract argument works for every phase measure with a nonzero atom (using its collision mass), and makes no assertion about limits when r tends to 1 with M.
