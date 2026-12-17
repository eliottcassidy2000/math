# Shared offset: exact blank threshold and integer quota window

**PROVED for the two-positive-site scalar model**, not for the arithmetic grid. Start with [the exact common-mode saturation and quota formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md). Instead of fixing offset variance while the read budget B increases, take λ=τ/B. This keeps both noise sources visible at leading order. The [noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes placing the blank in the real observation inventory from a formal subtraction of an unknown offset.

## The phase transition

The two positive sites are x and 1. In order (blank,x,1), the magnitudes of the aggregate coefficients are

    w(x) = (1/x, 1/[x(1−x)], 1/(1−x)).

If q=z/B is the fraction of z blank reads, their effective quota fraction is q+1/τ. For fixed q, optimize the two positive quotas by Cauchy–Schwarz, leaving the scaled variance

    J(x,q) = G(x)²/(1−q) + (1/x²)/(q+1/τ),
    G(x)=1/x+2/(1−x),  0≤q<1.

The continuous optimum has a positive blank fraction iff τ>3. For τ≥3 the optimal x is 1/2 and

    q=(1−3/τ)/4,        min B·Var = 64/(1+1/τ).

Indeed Cauchy–Schwarz across all three effective quotas gives (2/[x(1−x)])²/(1+1/τ), with equality at the proportional quotas; x=1/2 fits exactly iff τ≥3. For τ<3 an interior optimum would first satisfy equality in the same quota inequality locally, hence force x=1/2 by its strictly decreasing then increasing one-variable objective, an impossibility. Thus q=0. The boundary optimum x is unique by strict convexity of G²+τ/x², and lies between √2−1 and 1/2 for 0<τ<3, as seen from the derivative at both endpoints. At τ=0 take x=√2−1 and no blanks. For 0<τ<3 the inward derivative in q is strictly positive: stationarity in x gives τ=x³GG′ and hence τ/(xG)=x²G′=−1+2(x/(1−x))²<1. Rounding the optimal positive quotas at q=0 loses O(B^-2) in B·Var. In contrast, near the unique minimum retaining even one blank costs Ω(B^-1) in B·Var by that strict derivative. Far from the continuous optimum there is a fixed positive gap, so all sufficiently large physical optima have no blanks. For τ>3 rounding gives convergence of the optimal physical quota fractions to their continuous values. The same rounding uses no extra arithmetic sites in the source: this is only the scalar model.

## Critical window and exact leading rounding tax

For fixed real κ let τ=3+κ/B and take B→∞. Define the real centers

    z_* = B(1−3/τ)/4,
    k1_* = B(1+1/τ)/2,
    k2_* = B(1+1/τ)/4.

They sum to B; z_* may be negative. Minimize over integers z≥0, k1,k2≥1 with z+k1+k2=B, and let δ=(z−z_*, k1−k1_*, k2−k2_*). Define

    Q(δ) = 108δ0² + 54δ1² + 108δ2² − (54/5)(δ2−δ0)².

Then the exact minimal physical variance has the asymptotic expansion

    Var_min = 64/(B(1+1/τ)) + B^-3 min Q(δ) + O_κ(B^-4).

This is an integer quota effect, not another noisy read. To derive it, use x=1/2+h/B at the real proportional solution with effective blank fraction 1/4·(1+1/τ). At τ=3 the effective fractions are (1/3,2/3,1/3), the weights are (2,4,2), and the weight derivatives are (−4,0,4). The sum of their second derivatives is 64. Thus the quadratic coefficient in B·Var is the sum of (w_i′ h−6δ_i)²/p_i plus 384h², with p=(1/3,2/3,1/3). It equals

    480h² −144h(δ2−δ0) + 108δ0²+54δ1²+108δ2².

Minimizing over h subtracts the displayed 54/5 term. The quadratic is positive definite; the actual τ differs by O(B^-1), affecting only the next order. For localization, a feasible rounded candidate (clamp z at zero if needed) has a bounded δ and variance within O(B^-3) of the continuous unrestricted minimum. Equality in the Cauchy bound singles out that continuous solution. Compactness away from x=0,1 and quota collapse first forces all minimizers to approach it; the positive definite Hessian then bounds h and δ uniformly. Thus the Taylor remainder is uniform on all candidates that can win, including when z_*=O(1) lies slightly outside the physical constraint.

At exactly τ=3, every z≥1 has Q≥(432/5)z², using (δ2−δ0)²≤2(δ2²+δ0²). Taking z=0 and rounding k2 to the nearest integer to B/3 gives Q≤84/5. It follows that **even at the critical value every sufficiently large optimum takes zero blanks**, with rounding tax 0 when 3 divides B and (84/5)B^-3 otherwise, up to O(B^-4). When 3 divides B the continuous lower bound 48/B is attained exactly. The physical threshold and its quota window are properties of this specified shared-offset observation model; no such covariance is assumed for the Artin source.
