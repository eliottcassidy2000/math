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

## The entire nonnegative critical staircase

The concurrent [first-switch calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b8946a7400f6414504e0c3f20f7cf857da3b8e42/research/artin-common-mode-first-blank-critical-quota.md) gives the first switch in each residue of B. The exact quadratic above gives *every* switch at fixed nonnegative κ. For B=3m+r, 0≤r<3, put k2=m+j. In the range 0≤κ<36 the winning number z visits 0,1,2,3 in that order with the listed switches:

| r | κ values at successive switches | j at z=0,1,2,3 |
|--:|--|--|
| 0 | 7,18,29 | 0,0,−1,−1 |
| 1 | 5,19,30 | 0,0,0,−1 |
| 2 | 6,17,31 | 1,0,0,0 |

Adding 36 to κ adds three blanks and decreases j by one. Thus the spans between successive blank purchases are periodic rather than identical. Away from a listed switch, these quotas are eventually the unique optimum over integers (the positive sites are optimized too). At the turning κ itself this leading order allows either adjacent choice and does not determine the next term.

For a short exact check, the limiting differences from the real centers are δ0=z−κ/12 and δ2=j−r/3+κ/36; δ1=−δ0−δ2. Up to the factor 108/5 the quadratic equals (40/7)δ0²+7(δ2+3δ0/7)². On [0,36], z outside [0,3] costs at least 40/7, while rounding z to the closest integer to κ/12 and j to its nearest target costs at most 40/28+7/4. For 0≤z≤3 the nearest j is among −1,0,1. For those twelve candidates set X0=36z and Y0=36j−12r; after dropping the common κ² term their costs have the order of the affine lines

    7X0²+6X0Y0+7Y0² − κ(36X0+4Y0).

Direct line intersection gives the table; comparison at interval endpoints suffices since all differences are affine. Increasing κ by 36 and replacing (z,j) with (z+3,j−1) leaves both δ coordinates invariant, proving the periodic law. This is the fixed-κ layer as B→∞, not an assertion for κ growing with B.

## Resolving every tie: only two finite corrections

The [first-switch cubic corrections](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bd9782623675a5eb491fe25089078758238b66b5/research/artin-common-mode-blank-switch-third-order-residue-correction.md) extend to all the switches. In the reciprocal parameter K=3B−9/λ, let K0 be any of the preceding staircase switches, including any fixed nonnegative number of whole periods. If the endpoint quota drops by one at that switch (j decreases), the finite switch is **exactly K=K0** for all sufficiently large B. Otherwise its location is

    K_switch = K0 − 301/(135B) + O(B^-2).

Thus in variance coordinates λ=3/B+K0/B²+g/B³+O(B^-4), there are only two possibilities, g=K0²/3 in the first case and g=K0²/3−301/135 in the second. All statements fix K0 while B grows. In particular, the preceding sentence saying that the leading term cannot decide the tie is not an assertion that the tie is inaccessible.

**Reflection case.** For j decreasing, the interior quota is unchanged. At K0 the old and new *effective* blank and endpoint quotas are interchanged: this can be checked directly in the table using 1/λ=B/3−K0/9. The reflection x↦1−x interchanges the blank and endpoint coefficient magnitudes and preserves the interior magnitude. The two optimized variances agree exactly. The difference has nonzero derivative at its leading crossing, by the different affine slopes in the table, so this is the local switching point.

**Cubic comparison in the other cases.** In the same reciprocal coordinate the real quota centers are exactly z_*=K/12, k1_*=2B/3−K/18, k2_*=B/3−K/36. Put E=B+1/λ; the effective centers are E·(1/4,1/2,1/4). For fixed δ, expansions around those centers have coefficients depending only on δ and powers of 1/E. Under K↦K+36, (z,j)↦(z+3,j−1), δ does not change, and E changes only by −4. Hence the leading cubic comparison at a quadratic tie, and its resulting order-1/B switch shift, are invariant through all fixed periods.

The six non-reflection tests in one period can be reproduced by the following short polynomial comparison. Write y=1/B, J=j−r/3, p=(1/3,2/3,1/3), d=(z−K0/9,−z−J,J), and h=(3/20)(J−z+K0/9). The effective quota fractions are p+dy **exactly** at the reciprocal coordinate K0. Use these weight polynomials through cube order:

    (2−4hy+8h²y²−16h³y³,
     4+16h²y²,
     2+4hy+8h²y²+16h³y³).

Square the three weights, divide by p_i+d_i y, and take the coefficient of y³ in the sum. The shift in the optimal x at order y² cannot alter this coefficient, since h already minimizes the quadratic. Subtract the old bank's cubic coefficient from the new one's. Dividing its negative by the difference of the quadratic slopes gives −301/135 in each non-reflection row (and zero in each reflection row). These are elementary rational comparisons at (r,K0)=(0,7),(0,29),(1,5),(1,19),(2,17),(2,31). The local analytic optimum follows from its nonzero x-Hessian, and the two distinct quadratic slopes give the stated error order by expanding the crossing. No finite-B switch away from these fixed neighborhoods is asserted.
