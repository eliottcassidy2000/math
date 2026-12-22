# Near-shortest critical carry words have a forced square-time sign profile

[Kaczynski's matching upper proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) and [first-root lower test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) give the sharp unrestricted length coefficient C_*=4τ/π² with τ=log(17)/log(81/64). The following stability statement is about **every near-shortest witness**, not only the sign-based construction used for existence.

Let L_r/r³→C_* along any sequence of critical r-mark unrestricted integer witnesses. Orient each witness to have positive boundary carry b=17^r, and reverse it into e_j=81y_j−64y_(j+1), y_0=b, y_(L_r)=0. Write D=17b+65. On each fixed interval of the rescaled coordinate t=j/r, both e_j/D and y_j/b, viewed as piecewise constant functions, converge in L¹ to
```
S(t)=sign sin(π sqrt(t/τ)).
```
Values at the isolated zeros can be assigned arbitrarily. Thus the first macroscopic changes of sign are at τ,4τ,9τ,… in scaled time, in the sense of convergence in mean, not exact physical switch times. Almost all sites of any fixed compact interval within one sign band approach the same cap in the sense that the fraction farther than any fixed tolerance tends to zero.

## Equality forces the witness, not just the optimum length

Put n=r+1, x_j=j/(L_r−1), x_1^*=(1−cos(π/n))/2, and use Kaczynski's test Q(x)=[U_r(1−2x)/n]·x_1^*/(x_1^*−x). The fraction extends at the first zero. Set σ(x)=sign U_r(1−2x), taking unit signs at zeros. The half-mass identity says that Qσ equals +|Q| before x_1^* and −|Q| after it, with total integral zero. The published estimates bound both sup|Q| and variation |Q| uniformly; hence the grid sum of Qσ is O(1), since there is only one additional jump. The vanishing digit marks give Σ_j Q(x_j)e_j=0 exactly. Subtracting these two identities gives
```
sum_(x_j>x_1^*) |Q(x_j)| (1−σ(x_j)e_j/D)
 = sum_(x_j<x_1^*) |Q(x_j)| (1−e_j/D) + O(1).
```
All displayed summands are nonnegative; a grid point equal to x_1^* changes only the O(1).

For any fixed ε>0, all j≤(τ−ε)r have e_j/D=1+o(1) uniformly. Indeed |y_j|≤D/17 by backwards geometric summation from zero, and the inequality e_j≤D implies b−y_(j+1)≤(81/64)(b−y_j)+65/64 starting from zero. These two bounds force y_j/b and y_(j+1)/b to tend uniformly to 1 on the stated prefix. The cut occurs at j=(L_r−1)x_1^*=(τ+o(1))r. The remaining prefix has at most (ε+o(1))r sites and bounded |Q|, so the right side divided by r tends to zero (first pass to large r and then let ε decrease to zero). Thus the same is true of the nonnegative weighted defect on the left.

There is a quantitative version of the weighted defect. The prefix recurrence gives b−y_j≤K(81/64)^j, and the backwards bound gives b−y_j≥−65/17. Thus 1−e_j/D=O(((81/64)^j+1)/b) with a uniform constant. Summing up to floor(τr) costs O(1), by a geometric sum. Any further sites before the first-root cut cost at most two each. The displayed weighted defect, including the prefix, is therefore O(1+((L_r−1)x_1^*−τr)_+)=O(1+(L_r−C_*r³)_+/r²), for sequences with bounded L_r/r³. On compact bands avoiding the limiting zeros this controls the total digit L¹ error (before dividing by r), since |Q| is bounded below there and the signs agree for large r. In particular length excess O(r²) forces only O(1) total normalized digit defect on any such band, a stronger test of the pinned phase than just checking its parity at the first turn.

On any bounded t-interval, put z=π sqrt(t/τ). The scaled Q converges to (sin z/z)/(1−z²/π²), with the removable values included. For the L¹ conclusion it suffices to use compact subintervals away from the zeros and removable positions, where the convergence is uniform and the limiting |Q| is bounded below. There σ(x_floor(rt))=S(t) for all sufficiently large r. Small neighborhoods of the finitely many discarded points cost arbitrarily little since |e_j/D|≤1. This proves digit convergence, including the initial band by the forced-prefix estimate.

For the carry convergence use y_j=(1/81)Σ_(h≥0)(64/81)^h e_(j+h), extending the digit list by zeros. For each fixed h the r-scaled shift h/r tends to zero and the limiting step function is L¹-continuous under translation on compact intervals. The tail of this geometric average is uniformly small. The prefactor after dividing by b is D/(17b)→1, so the carry limit is the same profile.

This result concerns the unrestricted sign-word model, not Collatz descent. The natural next test for a pinned phase is whether its local admissibility rules prohibit saturation across any whole square-time sign band; a few isolated forbidden sites cannot contradict this L¹ statement.

## Three historical mechanisms
- [The six-colour three-wing boundary tensor](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/adaptive_budgets_smooth_interfaces_20261020/README.md): a recorded boundary is not the full interior witness. Here equality in a signed dual test is exactly the extra ingredient needed to recover interiors in mean.
- [A000568's anti-involution fold](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/a000568_recursive_pole_families_metagraph_rank_diagrams_20261208.md): a reflection changes the bookkeeping but preserves the named orientation packet. Here reversing the carry list and fixing the boundary sign are essential before comparing profiles.
- [The complete-tail continued-fraction cover](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_smith_farey_ceiling_full_integral_test_20261210.md): charging whole groups rather than isolated points motivates keeping only compact sign bands in the rigidity statement, leaving the thin interfaces as an explicit uncontrolled set.
