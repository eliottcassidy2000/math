# Sharp degree energy for the circular tournament comparison of real-power sums

Starting source: Hongliang Wang, [*Discrepancy of sums of real powers and second-moment estimates*](https://arxiv.org/html/2612.20263v1#S1.SS1), especially Theorem 1.1 and the first- and second-derivative bounds. The calculation below gives an explicit leading **degree energy**, not just discrepancy, and retains the two endpoint phases of the dyadic block.

Fix α>0, 0<θ<43/117, integer k≥2, and any k signs ε_i∈{−1,+1}. Let μ_N be uniform on the circle-valued signed sums Σ_i ε_i α n_i^θ with n_i independently uniform in N<n_i≤2N; tuples, not distinct values, have equal weight. For a continuously variable anchor x define the circular tournament degree bias
```
D_N(x)= μ_N((x,x+1/2]) − 1/2.
```
This is the balance of one half-circle out-neighborhood. Its energy below is integrated over a **uniform continuous anchor**, not over the empirical tournament vertices. The same definition works with ties because the endpoint convention is fixed; orientation-breaking ties affect only a null set of anchor values.

Write Φ_N=α(2^θ−1)N^θ. If θ<3/(2k+1), then
```
N^(2kθ) ∫_0^1 |D_N(x)|² dx
 = 2/[π²(2παθ)^(2k)] · Σ_{h≥1 odd} | 2^(1−θ)e(h Φ_N) − 1 |^(2k) / h^(2k+2)
   + o(1).
```
Here e(t)=exp(2πit). In particular the energy is of exact order N^(−2kθ), with an explicit bounded positive phase-dependent profile. For k=2 and k=3 the additional θ restriction is automatic throughout Wang's range. All sign choices have identical energy, although their signed pointwise degree functions can differ.

## Fourier transfer and the high-frequency bound

The Fourier coefficients of the half-circle kernel vanish at nonzero even h and have magnitude 1/(π|h|) at odd h. For the signed sums, |μ̂_N(h)|=|S(h)/N|^k with S(h)=Σ_{N<n≤2N} e(α h n^θ). Thus Parseval gives the energy exactly as 2/π² times Σ_{h≥1 odd} h^(−2)|S(h)/N|^(2k). This is also why replacing a sum by a difference costs nothing for this particular statistic.

Choose a fixed sufficiently small c>0. For h≤c N^(1−θ), the first derivative stays in one interval away from a nonzero integer and gives |S(h)/N|≪N^(−θ)/h. For fixed h, comparison of sum and integral costs O_h(N^θ); two integrations by parts give the leading endpoint term
```
S(h)/N = N^(−θ) [2^(1−θ)e(α h (2N)^θ) − e(α h N^θ)]/(2πi αθ h)
          + O_h(N^(−2θ)+N^(θ−1)).
```
The error is lower order because θ<1/2. The uniform low-frequency bound gives a summable majorant h^(−2k−2) after scaling, so one can use the fixed-h expansion on a finite prefix and then make its remaining low-frequency tail arbitrarily small uniformly.

For a dyadic block H≥c N^(1−θ), Wang gives Σ_{h∼H}|S(h)/N|²≪H/N. Up to H∼N^(2−θ), the second-derivative bound gives |S(h)/N|≪(H/N^(2−θ))^1/2; its reciprocal term is smaller at this H. Beyond that range use |S(h)/N|≤1. The block contribution to the unscaled energy is therefore at most
```
O( (NH)^−1 min(1,(H/N^(2−θ))^(k−1)) ).
```
Summing gives O(N^(−3+θ) log N), with no logarithm needed for k>2. This is o(N^(−2kθ)) in the stated range. The first odd harmonic gives the positive lower bound directly because 2^(1−θ)>1.

## What transfers to the order and gluing questions

A finite arc comparison is an interval observable with a *named orientation*, while the energy uses its absolute Fourier square and only the odd harmonics. It cannot recover phases or membership by itself. At any fixed finite anchor bank the full circular signature distribution is controlled by interval discrepancy: R anchors give at most 2R half-open arc cells, so total variation between empirical and uniform signature laws is at most R times circular discrepancy (use separate tie symbols and add their mass if choosing a different boundary convention). The continuous energy theorem is not a statement about consecutive prime gaps, a new prime selector, or the arithmetic comparison in the Lean source. It supplies a clean analytic reference where the degree of cancellation is actually priced, and identifies the mark discarded by squaring.
