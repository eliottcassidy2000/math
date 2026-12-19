# The global nonlinear Rule 126 plateau has a sharp boundary correction

The [nonlinear two-law lift](https://github.com/eliottcassidy2000/math/blob/92ed4d37bcde96426dd5bb26564027275ba171df/research/weil-rule126-nonlinear-adaptive-plateau-exponential-gap.md) bounded the gap from the linear envelope. For a compact rectangular parameter box one can identify the **leading constant of that gap**. It is a boundary effect: a pair achieving nearly the linear optimum must use unequal poles, and the best pair puts one pole exactly at the upper endpoint. In contrast to the [fixed interior midpoint correction](https://github.com/eliottcassidy2000/math/blob/cfabc6a3b8d01bf85e0ff2f58a567fd1a42b4ee7/research/rule126-envelope-nonlinear-symmetric-pair-cubic-correction.md), it is of second order in the error scale.

## Statement

The model is w+d/(k+b); use a compact nondegenerate box with 0<d_min<d_max and b_min<b_max. Permit integer depths from a fixed lower cutoff through N, where k+b_min≥8. Observational errors at depth k are at most εr^(−k), with ε fixed positive and e arbitrarily corrupted distinct depths. Read budget is at least 2e+4. Write M=N−2e and let M→∞ (e may grow). Let τ=εr^(−M), and take the three active k_i=M−p_i, where p_i∈{0,1,6}. Set z_i=k_i+b_max and l_i=1/product_(j≠i)(k_i−k_j). Write

    J = Σ |l_i| r^p_i,
    J1 = Σ |l_i| r^p_i z_i,
    U = τ Σ |l_i| r^p_i z_i².

The nonlinear minimax radius R, also allowing randomized adaptive selection and worst-case expected absolute error, obeys

    U − R = (2 J²/d_max + o(1)) τ² M^5.

The limits here depend on M, not N separately. Use the [uniform finite-depth local seed certificate](https://github.com/eliottcassidy2000/math/blob/92319de15d606b12c23afe6e1cb251604e952e20/research/gauss-rule126-exact-finite-depth-spare-plateau.md) for the active triple and the strict gap for other relevant triples. For the fixed-seed upper bound one needs a gap that is uniform as e grows. Choose the shifted seed whose unshifted six offsets are {0,1,2,3,5,8}. Normalize offsets by subtracting 2e, so every seed offset p is ≤6. Any triple using a site p<−L has uniformly small cost relative to τ M² as L grows. A summand with its site below −L/2 is exponentially small because its weight is at most a constant times r^p(1+|p|)² and all spacings are at least one. Any other summand has a denominator factor ≥L/2 from the very deep site, and bounded normalized numerator. Hence any shared four-set containing such a site has a triple with a fixed strict gap below U. The other four-sets use only p in [−L,6], a finite collection not depending on e; each occurs in a seed for some fixed e and hence inherits the [strict-or-active witness](https://github.com/eliottcassidy2000/math/blob/4481953f26b38ae40023c133c9e7c90764900837/research/weil-rule126-spare-read-plateau-uniform-finite-depth.md) from the fixed-e limiting argument. This proves the required uniform relative gap for nonactive witnesses.

## Pair giving the lower bound

Set z=k+b_max. For two laws with b_i=b_max−α_i, the difference has numerator P(z) and denominator (z−α_1)(z−α_2). For α_2=0 choose the interpolating P with

    P(z_i) = 2τ sign(l_i) r^p_i z_i(z_i−α_1).

Put Z=z_0 z_1 z_2, C0=2τ Z J1 and C1=2τ Z J. The constant term of P is C0−α_1 C1, because Lagrange interpolation at zero multiplies l_i by z_j z_h. Set d_2=d_max and choose α_1=C0/(d_max+C1), so P(0)=d_2 α_1. The other coefficients determine Δw and d_1 uniquely: the numerator of the difference of the two laws at these poles is

    Δw z² + (d_1−d_2−α_1 Δw)z + α_1 d_2.

The z coefficient of the interpolation is −4τ M³ J(1+o(1)), whereas α_1 Δw=O(τ²M⁶). Thus d_1<d_max and remains above d_min. The two w parameters can be centered in their allowed interval. The pole displacement is O(τM⁴), so both poles are allowed. The half-separation of limits is exactly U−τ α_1 J1.

This interpolation fits the whole tail k≤M, not just the active triple. The tail bands for the numerator have weights (k+b_max)(k+b_max−α_1)εr^(−k). On the fixed near depth offsets these are a vanishing relative perturbation of the old weights, and on the far tail they retain the uniform lower bound that excludes far triples. Thus the active triple stays uniquely cheapest among all tail triples. Duality on every four-set containing that triple forces its extremizer to meet the extra band's bound, exactly as in the [linear adaptive certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/1f1c6325838646873c326d37156d1e05eb2aa2ac/abstract-concepts/rule126-adaptive-depth-reads-global-plateau.md). Give the midpoint readings on the tail and split the deepest 2e sites evenly between the two exact laws. This yields a common transcript even with adaptive or randomized reads. Since α_1∼2τ M⁴J/d_max and J1∼MJ, this proves R≥U−(2J²/d_max+o(1))τ²M⁵.

## No larger pair in a fixed optimal seed

Return the midpoint of all feasible values from one fixed seed. A pair of feasible laws has a shared four-set. If that set admits a strictly cheaper triple with a limiting gap, its target separation is already smaller at leading order. Otherwise the active triple is shared. Orient the pair so Δw≥0. Put A=α_1+α_2 and D=α_1α_2. The active bands imply

    Δw/2 ≤ U−τ A J1+τ D J.

The α_i are nonnegative and bounded independently of M, so any pair within O(τ²M⁵) of U must have A=O(τM⁴). To price the constant term, let h_i>=0 be the deficit of sign(l_i)P(z_i) from its allowed maximum 2τ r^p_i (z_i−α_1)(z_i−α_2). Then Σ|l_i|h_i=O(τ²M⁵). At z=0 these deficits are magnified by only O(M²), so their constant-term effect is O(τ²M⁷)=o(τM⁴). The effect of using the displaced denominator rather than z_i² is also O(τ²M⁷). Hence P(0)∼2τ M⁴J. But the exact numerator gives

    P(0)=Δw D − d_1 α_2 + d_2 α_1 ≤ Δw D+d_max A.

It follows that A≥(2J/d_max+o(1))τM⁴. Substituting in the separation bound, with τDJ negligible, gives Δw/2≤U−(2J²/d_max+o(1))τ²M⁵. Pairs not within O(τ²M⁵) of U cannot set the maximum because of the explicit pair above. This completes the matching asymptotic upper bound for the seed and hence for the minimax problem.

The model above is the specified adversarial contact-law envelope, not the actual errors of Rule 126 and not a Rule 30 prize result.
