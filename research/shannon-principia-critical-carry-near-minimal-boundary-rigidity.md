# Near-minimal critical carry words have a universal Chebyshev boundary profile

The [sharp cubic constant](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) is accompanied by a rigidity statement. Take **any** sequence of admissible unrestricted signed critical collisions with r vanishing Hasse marks and L/r^3 -> C_*=4 tau/pi^2, tau=ln(17)/ln(81/64). Orient the coefficient difference so its forced prefix is positive. Normalize the signed digits e_j by the critical digit cap D_r, and view them as a piecewise constant function of t=j/r. Then on every fixed bounded time interval they converge in L1 to
```
sign sin(pi sqrt(t/tau)).
```
Thus the averaged sign transitions lie at t=tau,4tau,9tau,..., not just the first transition. Microscopic excursions and the unscaled full tail are not asserted to converge. This is for unrestricted signed words, not Principia's pinned phase.

## Equality-defect argument on a single word

Use the [Chebyshev first-root test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md): n=r+1, x_j=j/(L-1), x_1^*=(1-cos(pi/n))/2, Q(x)=U_r(1-2x)x_1^*/[n(x_1^*-x)], with the removable singularity filled in. Set S(x)=sign U_r(1-2x), taking either limiting value at a zero, and f_j=e_j/D_r. All r marks vanish, so sum_j Q(x_j)f_j=0. Also integral S Q=0, by sine orthogonality. Since S Q is |Q| before x_1^* and -|Q| after, its variation is bounded uniformly: |Q| has the bound in the lower proof and the single jump costs at most 2 sup|Q|. Hence sum_j S(x_j)Q(x_j)=O(1) by elementary quadrature.

The actual minus ideal Q-weighted error has opposite signs on the two sides of the cut:
```
sum_(x_j>=x_1^*) |Q(x_j)| (1-S(x_j) f_j)
 = sum_(x_j<x_1^*) |Q(x_j)| (1-f_j) + O(1).
```
The right side is o(r). Indeed the cut lies at j/r -> tau. For every fixed kappa<tau the forced-prefix recurrence gives f_j >= 1-o(1) uniformly for j<kappa r. The remaining strip before the cut has at most (tau-kappa+o(1))r sites with bounded Q and bounded f. First let r grow, then let kappa tend to tau. This proves the asserted weighted error over the entire word is o(r), not just over selected windows.

On every fixed compact t-window the local scaling x_j~t/(C_* r^2) gives
```
Q(x_j) -> [sin(pi sqrt(t/tau))/(pi sqrt(t/tau))] / [1-t/tau],
```
with the removable values at 0 and tau included. The convergence is uniform there by the elementary sine-ratio limits (and cancellation at the removable point). The limiting weight is positive in absolute value away from the finite set of later switches in that window. Delete arbitrarily small neighborhoods of those times, where both digit and profile magnitudes are at most one; on the complement the weighted error implies the unweighted L1 error goes to zero. The discrete signs converge to the displayed sign on the same complement. Let the deleted neighborhoods shrink. This proves rigidity of each finite rescaled boundary window.

For the corresponding exact continuous box problem the first-root extremizer is unique up to changes on a null set: equality against Q saturates every remaining location at its forced sign. The discrete theorem above is its quantitative consequence at leading-order lengths, but does not give next-order lengths or unique individual digits.

## Three archive parallels

- [Ferrers optimal shield stability](../05-knowledge/results/shannon_ferrers_optimal_shield_stability_unique_density_20261210.md) suggested looking for a mesoscopic profile shared by near-minimizers rather than a unique finite word.
- [Grassmann sixth-weight equality orbits](../05-knowledge/results/shannon_hodge_rank7_8960_equality_orbits_20261210.md) suggested recovering structure from the places where the dual inequality saturates.
- [Rare Pollock window extrema](../05-knowledge/results/shannon_pollock_haar_sharp_tail_and_window_extremes_20261210.md) suggested proving the limit on each marked bounded window without assuming a uniform limit over the whole growing tail.
