# Exact directional and radial prefactors for the limiting MRB phase law

2026-12-11. In the [vertical MRB limiting phase law](mrb_vertical_haar_shifted_quartic_tails_phase_profile_20261211.md), let

    S=Σ a_j exp(iθ_j),    a_j=c(j+1/2)^(−3/4),    c=2^(−3/4)π^(−1/4),

with independent uniform phases. Keep Nemenyi's notation C=c^(4/3)∫₀^∞log I₀(v^(−3/4))dv, B=c ζ(3/4,1/2), and κ=27/(256 C³). As r→∞, the sharpened equivalents are

    Pr(Re S ≥ r) ~ [2^(3/16) · 8 C^(3/2)/(3 sqrt(2π))]
                   · (r−B)^(−2) exp(−κ(r−B)^4),

    Pr(|S| ≥ r) ~ 2^(3/16) sqrt(3) exp(−κ(r−B)^4).

There is no power of r in the radial prefactor. The constants here concern the limiting Haar series, not finite-height deterministic MRB deviations.

## 1. The midpoint constant, not just the cubic term

Write s=3/4, h(z)=log I₀(z), H(v)=h(v^(−s)), R=(cT)^(1/s), and K(T)=log E exp(T Re S). Then K(T)=Σ H((j+1/2)/R). Split the midpoint cells at N=floor R, so the boundary N/R is between cells, not inside one.

On the first N cells subtract v^(−s)+(s/2)log v. By the [large-argument Bessel expansion and its differentiated form](https://dlmf.nist.gov/10.40), the remainder has a finite limit at zero with error O(v^s) and second derivative O(v^(s−2)). Its sum-minus-R-integral is O(R^(−s)): the first cell costs O(R^(−s)), and the other cells are bounded by O(R^−1 ∫_(1/R)^(N/R)|H_remainder''|). The untouched tail has integrable second derivative and hence error O(R^−1). For the power term, midpoint errors past N have total O(N^(−s−1)); the finite first-N sum has the Hurwitz-zeta constant plus that error relative to its integral. Rescaling gives the term BT with error O(R^−1).

For log v the sum-minus-R-integral is exactly

    log Γ(N+1/2) − log Γ(1/2) − N log N + N,

which tends by [Stirling](https://dlmf.nist.gov/5.11) to (log 2)/2. Consequently

    K(T)=C T^(4/3)+B T+(3/16)log 2+O(T^−1).

There is no log T term: the half-integer lattice is essential. At the saddle T=T(r) with K'(T)=r, convex difference quotients give T~[3(r−B)/(4C)]³. Comparing the leading saddle and the actual saddle using the uniform o(1) cumulant error yields

    I(r)=T r−K(T)=κ(r−B)^4−(3/16)log 2+o(1).

## 2. A local Gaussian limit in the tilted plane

Tilt the product phases by exp(T Re S−K(T)). Put σ_x²=K''(T) and σ_y²=K'(T)/T (the latter is the transverse derivative of the radially symmetric cumulant). The first is asymptotic to (4C/9)T^(−2/3): multiply by T² and sum z²h''(z) on the same midpoint lattice. This is an integrable Riemann sum: the integrand in v is bounded near zero and O(v^(−2s)) at infinity. Its integral follows by differentiating twice the scaling identity ∫ h(αv^(−s))dv=α^(1/s)∫H at α=1. The second variance is asymptotic to (4C/3)T^(−2/3). Mixed covariance is zero by reflection of the imaginary coordinate.

Here are details that upgrade weak convergence to **uniform convergence of the standardized densities** in one and two dimensions.

- For z=Ta_j≥1, the tilted angular density exp(z cosθ)/(2π I₀(z)) has E|θ|^m=O_m(z^(−m/2)) for θ in [−π,π], by Gaussian bounds at its maximum. The centered third absolute moment of the corresponding vector is O((a_j/T)^(3/2)). Summing these terms gives O(T^(−3/2)) because Σ a_j^(3/2) converges. For z<1 use O(a_j³), with sum O(T^(−5/3)). After standardizing, the total third moment tends to zero, so the tilted centered vectors converge to the standard Gaussian by the Lyapunov criterion (or by the characteristic-function expansion). The same applies to the first coordinate alone.
- For the characteristic functions, use just the band j+1/2 in [R,2R]. It has order R independent terms with z bounded above and away from zero and a_j comparable to 1/T. Uniformly over this band and every direction angle, the characteristic function of the projection of exp(iθ) at frequency u is bounded by exp(−c u²) for small u. On each compact set bounded away from zero its modulus is at most ρ<1, and for large u it is O(|u|^(−1/2)). The first two facts are a covariance bound and non-lattice continuity. For the last, excise arcs of length |u|^(−1/2) around the two stationary points and integrate by parts on the remainder; the densities and their first derivatives are uniformly bounded. After standardizing the frequency is comparable to |ξ|T^(−2/3), and the band size is comparable to T^(4/3). The product is bounded by exp(−c'|ξ|²) up to a small constant times T^(2/3), exponentially small through any fixed larger multiple of T^(2/3), and bounded in the far tail by [C'(|ξ|T^(−2/3))^(−1/2)]^(c'T^(4/3)). Choose the tail cutoff with the inner factor <1 at the cutoff; its integral tends to zero in dimensions one and two. The other modes only decrease the modulus. Therefore the characteristic functions converge in L¹, and Fourier inversion gives the claimed uniform local limits.

## 3. Undoing the tilt exactly

For the directional tail at saddle T, write f_T for the standardized first-coordinate density under tilt. Then

    Pr(Re S ≥ r)= exp(−I(r)) ∫₀^∞ exp(−T σ_x u) f_T(u) du
                ~ exp(−I(r))/(sqrt(2π) T σ_x).

This uses uniform local convergence and Tσ_x→∞. For the radial tail, rotational symmetry gives density 2πv times the original planar density at (v,0). If g_T is the standardized planar density under the fixed tilt T=T(r), then

    Pr(|S| ≥ r)= [2π exp(−I(r))/(σ_x σ_y)]
        · ∫_r^∞ v exp(−T(v−r)) g_T((v−r)/σ_x,0) dv
        ~ [r/(T σ_x σ_y)] exp(−I(r)).

Here the two-dimensional standard Gaussian density at zero is 1/(2π), and changing variables w=T(v−r) gives the limit by the uniformly bounded planar densities. Since σ_y²=r/T, the last ratio is σ_y/σ_x→sqrt(3). Substituting the saddle and I(r) in the two formulas gives the claimed constants.
