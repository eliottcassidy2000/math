# Randomized minimax on a prime-square clock mixes two torsion orders

Consider inversion with a good edge in every nontrivial conjugate frequency pair, equal budgets, and an integral split of fixed mass m≥2. A randomized strategy samples one split and pays expected log leakage at each frequency. This is the convex relaxation, not a single marked integral defect. By [all-mass scalar optimality](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md), every nonnegative weighting has a one-outlier minimizer, so finite minimax allows us to restrict randomized strategies to one-outlier splits. Average over unit scaling: no worst-frequency expectation increases. On C_(p²), only the mass λ assigned to order-p separations matters; mass 1−λ goes to order-p² separations. For t=m−1, define
```
c_j = log(t+1) − (1/φ(p^j)) log((t^(p^j)+1)/(t^(p^(j−1))+1)).
```
This is the mean cost over primitive p^j-th root evaluations of a one-outlier pair, by Φ_(p^j)(−t). The exact two frequency costs are
```
unit frequency:             λ c_1 + (1−λ)c_2
nonzero multiple of p:      (1−λ)c_1
```
At m=2 both constants equal log 2, so the optimum is log 2 and pure order p² suffices. For m≥3, c_1>c_2: after extracting φ(p^j)log t from the logged quotient, the positive correction is the average on [p^(j−1),p^j] of (log t)/(1+t^u), strictly decreasing in u. The optimum is then the unique intersection
```
λ=(c_1−c_2)/(2c_1−c_2),     optimum = c_1²/(2c_1−c_2).
```
It lies strictly between c_2 and c_1. Pure order p is best deterministically by [the all-group minimax theorem](https://github.com/eliottcassidy2000/math/blob/d1c8ebcae10f09673e98582fe9bf7a4602e65977/research/shannon-arithmetic-tensor-all-odd-groups-minimax-exact-fano-classification.md), except at m=3, p=7, where a Fano triple is deterministically optimal. But for expected leakage every optimal *unit-symmetrized one-outlier distribution* assigns positive probability to both torsion orders. This is a different, exact use of the prime-power norm fibers; it does not equate a randomized cost with an admissible deterministic comparison.
