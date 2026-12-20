# Odd interiors have two subcritical crossover scales

The [physical-spacing crossover](https://github.com/eliottcassidy2000/math/blob/7ca892459414c079faf228c661b09b95bf885fc7/research/erdos935-critical-physical-spacing-subcritical-crossover.md) has a square-root threshold for two-hit even interiors. For an odd interior, k=2j+4 with j≥0, the [critical surviving-gap law](https://github.com/eliottcassidy2000/math/blob/0a1b2103dc3dd1ce25d641c6f1edc2f03663d05e/research/euler-erdos935-critical-odd-two-hit-integral-constant.md) produces an earlier crossover. Set B=s(1−s), b=ε/B, and α=(1−2s)/(1−s) as s approaches 1/2 from below. Keep the surplus horizon Z>0 fixed.

* If α/b→c in [0,∞), the volume is asymptotic to b^(j+2)/(j+2)! times the original critical integral with an extra numerator (1−c Σu_i)_+^(j+2), where u_i=1−exp(−a_i) for the surviving odd gaps a_i. The original finite horizon remains in this integral.
* If b≪α≪√b, the volume is asymptotic to b^(j+3)/[α(j+2)!] times the finite constant

      ∫_(x_i≥0, Σx_i≤1) (1−Σx_i)^(j+2) / ∏_(i=1)^j (x_(i−1)+x_i) dx_0…dx_j.

  The surviving physical odd gaps are now of order b/α, the even gaps of order α, and the two boundary gaps of order b. The constant no longer depends on Z.
* At α comparable to √b the symmetric scaling of every interior by √b gives the linear-plus-quadratic crossover integral of the previous note, with the odd path replacing the even path or diamond. When α≫√b the linear simplex law applies.

## Derivation from the exact two-hit polynomial

In the w coordinates the exact deficit divided by B is the two boundary values, plus α times the sum of the interior values, plus s/(1−s) times the adjacent pair products. There are j+1 odd interior values u_i and j even ones v_i. Holding the odds fixed, delete the α v_i terms for a lower bound and absorb the pair factors in the load coordinates, as in the critical odd-interior proof. For α/b bounded, each even and boundary original gap tends to zero at fixed positive odds and loads. The linear contribution from the odds tends to c Σu_i, leaving the load simplex shrunk by that amount. Its volume changes by the stated power. Dominated convergence uses the same integrable product of adjacent reciprocal sums, with boundary factors bounded.

In the intermediate regime set u_i=(b/α)x_i, v_i=α y_i, and boundary values equal to b times their load coordinates. The normalized loss tends to the sum of the boundary loads, Σx_i and Σ_i (x_(i−1)+x_i)y_i. The even linear terms vanish since α²/b→0, and the boundary-adjacent products vanish since b/α→0. The Jacobian is (b/α)^(j+1) α^j b²=b^(j+3)/α. For uniform domination use x_i≥0, Σx_i≤1 and the upper bound y_i≤C/(x_(i−1)+x_i) from the nonnegative pair terms. The product of these reciprocals is integrable on the x-simplex: weighted AM–GM with strictly decreasing weights on consecutive pairs leaves every coordinate exponent below one. Original-gap Jacobians are bounded by e^Z. At fixed finite rescaled coordinates all physical gaps vanish, so the horizon drops out. Integrating over the even and boundary loads proves the constant.

The last two regimes follow directly from the nonnegative linear-plus-quadratic polynomial and uniform boundedness of the rescaled coordinates due to the linear term. Thus the absence of a logarithm at the odd critical endpoint does not make the physical crossover a single scale. This is a statement in the fully spaced pulse model, not a pointwise result for Erdős #935.
