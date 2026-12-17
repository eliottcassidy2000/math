# Shared-offset blank threshold for every positive exponent

The [sine-model Chebyshev result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e973fcca8175b5e3247d5073a64456b429cc0e54/research/artin-common-noise-critical-scale-chebyshev-blank-transition.md) gives a blank threshold at Bλ=3 for two coefficients with exponent α=1. In the two-regressor design f(x)=x^α(1,x) for **any α>0**, the exact threshold on the same scale is
$
x_*=\frac{\alpha}{1+\alpha},\quad q_*=x_*^\alpha,\quad
\gamma_*=\frac{1+q_*}{1-q_*},\qquad \gamma=B\lambda.
$
Above it the sites are x_* and 1, and the fractions of physical reads at x_*, 1 and the blank are respectively
$
\frac{1+1/\gamma}{2},\qquad
\frac{q_*(1+1/\gamma)}{2},\qquad
\frac{1-q_*-(1+q_*)/\gamma}{2}.
$
The scaled variance is (4x_*^{-2\alpha}(1-x_*)^{-2}/(1+1/\gamma)). Below the threshold the continuous optimum has no blanks; neither does any sufficiently large exact integer optimum at fixed γ below threshold. These statements concern the shared-offset scalar experiment only.

For instance α=1/2 gives x_*=1/3 and γ_*=2+√3, whereas α=2 gives x_*=2/3 and γ_*=13/5. The threshold strictly decreases with α: the logarithmic derivative of q_* is log(x_*)+1/(1+α)<0. It tends to infinity as α decreases to zero, and to (e+1)/(e−1) as α grows. Thus the threshold itself distinguishes the exponents; the sine-model number 3 is not universal.

## Derivation

By [common-mode saturation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md) only x, 1 and possibly one blank site are needed, where 0<x<1. The signal weights have magnitudes (A=x^{-\alpha}/(1-x)), (b=1/(1-x)), and the residual common direction has magnitude (c=A-b). For blank fraction z, optimizing the positive quotas gives the scaled loss
$
(A+b)^2/(1-z)+c^2/(z+1/\gamma).
$
At γ=0 drop the second term. At γ>0 minimizing in z gives `max(0, [1−x^α−(1+x^α)/γ]/2)`. When the bracket is positive, the loss is (4A^2/(1+1/\gamma)), and the allocation is proportional to A:b:c after adding the phantom quota 1/γ to the blank. The unique minimum of A occurs at x_*. Feasibility there first holds at γ_*. Cauchy–Schwarz proves global optimality whenever it is feasible, including equality at γ_*.

If 1<γ<γ_*, positive blanks are feasible only for x<x_b=[(γ−1)/(γ+1)]^(1/α)<x_*. The blank branch decreases all the way to this boundary, because A decreases for x<x_*. The no-blank branch is differentiable and has the same strictly negative derivative at x_b (the derivative of the loss with respect to z vanishes there). Thus all global minima lie strictly above x_b and have no blanks, with strictly positive blank marginal cost. When γ≤1 there is no positive-blank branch for x>0 and the blank marginal cost is again strictly positive at any optimum. Endpoints x=0,1 cannot minimize because the positive-quota loss diverges. Therefore the continuous minimizer set is compact, with a uniform positive blank marginal for fixed γ<γ_*. Rounding a no-blank optimum on its active face costs O(B⁻²) in scaled variance, whereas any one blank near that set costs at least a constant times B⁻¹. This proves the eventual integer exclusion. Above threshold, rounding the three positive fractions gives the continuous value divided by B to O(B⁻³), by cancellation of the linear rounding term.
