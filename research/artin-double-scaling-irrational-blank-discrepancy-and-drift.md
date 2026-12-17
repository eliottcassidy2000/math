# A slowly drifting finite-frequency cutoff leaves a measurable quota bias

**PROVED in the raw-sine continuous-site calibration model.** The [finite-frequency double scaling](https://github.com/eliottcassidy2000/math/blob/0359b1309dafdd010ed0a808dcd6b6898c349509/research/artin-finite-stieltjes-integer-blank-double-scaling.md) shifts both the critical threshold and the quota phase. The [quadratic-irrational discrepancy estimate](https://github.com/eliottcassidy2000/math/blob/dfcfbc455f9f4666305b2ff7a51aac46f8ae30bb/research/artin-irrational-blank-count-logarithmic-finite-discrepancy.md) controls a stationary window. Together they give both a rate and a sharp leading bias for a slowly moving frequency cutoff. This is not a discrete resonance-grid theorem.

Let ρ_B=B/Ω_B²→ρ, let λ=(2+√3)/B+κ/B², and retain J and r from the two-bin raw-sine calculation. On replacing ρ by the instantaneous ρ_B, the effective threshold and phase there hold with **uniform error O(1/B)**. Indeed ε=ρ_B/B=O(1/B), so the multiplied Taylor remainders are O(Bε²), and the localized quota expansion also has error O(1/B) in its critical quadratic. The resulting indicator is membership of a moving union of phase intervals, except possibly within O(1/B) of its boundaries. Use the fixed irrational phase generator α=(3−√3)/2; absorb the deterministic moving phase shift into the interval endpoints.

Take budgets B=b+qj for fixed b,q≥1, j=0,…,N−1. In the interior of any one [linear density ramp](https://github.com/eliottcassidy2000/math/blob/b00289114e64a027afbf6c8e0becbca568a67ec6/research/artin-irrational-blank-phase-exact-transition-densities.md), let p(ρ) be the predicted fraction using the larger of the two neighboring blank quotas. In that ramp p′(ρ) is the positive constant furnished by the clamp formula and the derivative of the effective threshold κ_eff=κ+2Jρ/(1−r)². Then:

1. If ρ_B=ρ+O(1/B), the actual count is Np(ρ)+O(log(2+N)).
2. If ρ_B=ρ+c B^(−a)+o(B^(−a)) with 0<a<1, the actual count is

       Np(ρ) + c p′(ρ) q^(−a) N^(1−a)/(1−a) + o(N^(1−a)).

The second assertion is sharp whenever c≠0. In particular a bare assumption ρ_B→ρ cannot support a uniform logarithmic error bound. The constant phase shift from the finite-frequency model does not affect the leading *measure* bias, although it remains essential for individual cosine decisions or for finite sine reads.

## Proof

For the first assertion the exact indicator differs from the stationary one only in a boundary band of size O(1/B), now including both analytic error and phase motion. The dyadic separation and continued-fraction interval count from the stationary result apply unchanged.

For the second fix 0<δ<1/2 and block the progression indices into geometric bands J≤j<(1+δ)J (integer endpoints). Discard a finite initial range and truncate the final block at N. On such a band the phase interval endpoints differ from the ones at the initial B by at most O(δ J^(−a))+o(J^(−a)), using the given asymptotic to bound the variation even when ρ_B need not be monotone. The uniform O(1/B) comparison error fits into this same estimate. There are two fixed interval unions bracketing every actual indicator on the band, obtained by expanding or contracting around the frozen finite set of endpoints. Their measures differ by at most O(δ J^(−a))+o(J^(−a)); the bounded-type rotation counts either fixed union with error O_q(log(2+J)). Consequently the true count is the sum of instantaneous measures p(ρ_B), up to a total error O(δ N^(1−a))+o(N^(1−a))+O_δ(log²(2+N)). The little-oh is uniform once the initial range is far enough out; summing follows by comparison with Σj^(−a). First take N→∞, then δ→0, to remove the error on the drift scale.

Finally the measure on the ramp is affine, so the sum equals Np(ρ)+p′(ρ) Σ(ρ_B−ρ) up to a bounded initial contribution. Standard power-sum comparison yields the stated coefficient. This argument keeps the same deterministic phase for both quota costs; it does not replace them with independent rounding noise. At a plateau endpoint the interior affine derivative must instead be replaced by the appropriate one-sided derivative for the drift direction.
