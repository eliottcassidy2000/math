# The quadratic phase-bank lower bound holds for every fixed deficit ratio

The [marked Pell phase-bank result](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) gives the upper bound O(M^-2) for all deficit ratios r and a matching lower bound for r<1/2. The lower bound extends to **every fixed 0<r<1**. Individual Fourier coefficients of the deficit measure may be small or vanish, so apply the Fejér estimate to the *combined* measure, not to the bank alone.

Let μ be any positive probability bank of at most M shifts, let λ_r be the geometric deficit measure, and put ν=λ_r*μ. The positive measure ν contains a translated copy of (1−r)μ from the first deficit atom. Therefore the sum of squared atom masses of ν is at least (1−r)^2/M: each shifted bank atom contributes at least its own mass, and coincidences can only increase the squared masses. More precisely let a be the mass of any atom of λ_r; the argument works with a²/M.

For an integer K, the Fejér kernel of degree K is nonnegative and has value K+1 on the diagonal. Thus
```
Σ_(|n|≤K) (1−|n|/(K+1)) |ν̂(n)|² ≥ (K+1)a²/M.
```
Take K=ceil(2M/a²). Subtracting the constant term leaves at least one unit of Fourier square mass among 0<|n|≤K. The circle transfer kernel P_b in the marked quota law has Fourier coefficients bounded below there by c_b/(1+K²). Parseval now gives
```
||P_b*ν − mean(P_b)||_∞ ≥ ||P_b*ν − mean(P_b)||_2
                           ≥ c_b/(1+K²)
                           ≫_b a^4/M².
```
In particular a=1−r suffices, even arbitrarily close to r=1 if r is held fixed while M grows. The evenly spaced bank still gives O_b(M^-2) since it retains only the harmonics divisible by M. The fixed-r optimal order is therefore exactly M^-2, with no dominance hypothesis on any deficit atom. This does not optimize the joint regime r→1 as M→∞, or say that the first surviving harmonic of the uniform bank must be the one at M.

The same argument works for a probability measure with any atomic component, even if it also has a continuous part, when the base transfer has two-sided power-law Fourier decay. With coefficient order |n|^-s, s>1, the sharp fixed-measure order is M^-s by the same lower bound and uniform-grid upper bound. This is a result about the limiting marked Pell quota clock, not a bound for unrestricted Erdős #367.
